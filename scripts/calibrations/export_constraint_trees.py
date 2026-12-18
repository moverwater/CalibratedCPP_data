#!/usr/bin/env python3
"""Write the calibrations of every analysis in the paper as a constraint tree in Newick format.

The trees are in the annotated Newick format of CalibratedCPP's ``CalibrationForestParser``, which
BEAUti's Calibration Manager reads (``Import Newick...``, or drop the file onto it):

    ((A,B)[&name=Clade1,lower=5,upper=10],C)[&name=Root,lower=15,upper=30];

Each calibrated clade is an internal node with its name and the bounds of its calibration (the
interval holding most of the calibrated age's prior mass; the distribution itself is a modelling
choice made in BEAUti, not part of the tree). Clades nest as in the analysis. Taxa in no calibrated
clade hang from the root. When the root is not calibrated (the stem-conditioned scenarios), the top
node is marked ``virtualRoot=true`` so it is not read as a clade.

The calibrations are read from the BEAST XMLs that were run (or, for the well-calibrated study, from
the LPhy models that its trees were simulated from), so the trees are what the chains used:

    python3 export_constraint_trees.py            # writes ../../calibrations/*.newick and checks them
    python3 export_constraint_trees.py --check    # only compare the files with the XMLs
    python3 export_constraint_trees.py --verify   # also read every tree back with CalibrationForestParser

--verify needs Java and the CalibratedCPP jars (run it in the container: ./reproduce.sh calibrations).
It parses each file with CalibrationForestParser, the class BEAUti's Calibration Manager uses
(CheckConstraintTrees.java), and checks that it finds the same clades, bounds and taxa as the XMLs.
"""

import os
import subprocess

import argparse
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
REPO = SCRIPTS.parent
OUT = REPO / "calibrations"

# output name -> (source, description). Several XMLs of one analysis (replicates, data settings,
# calibration-prior schemes) share their calibrations; the script checks that they agree.
ANALYSES = {
    "felids": (
        sorted((SCRIPTS / "cats" / "xmls").glob("*.xml")),
        "Felidae (Fig. 3, S8): root and three clades, all six analyses"),
    "primates": (
        sorted((SCRIPTS / "primates" / "xmls").glob("*.xml")),
        "Primates (Fig. 4, S9, S10): nine calibrations, all three calibration schemes and both tree priors"),
    "validation_fixStem": (
        [REPO / "outputs/validation/lphy_vs_mcmc/fixStemMCMC.xml",
         REPO / "outputs/validation/lphy_vs_mcmc/fixStemMCMC_not_cond.xml"],
        "LPhy vs MCMC, 100 taxa, stem age fixed at 3 (Fig. S4)"),
    "validation_fixRoot": (
        [REPO / "outputs/validation/lphy_vs_mcmc/fixRootMCMC.xml",
         REPO / "outputs/validation/lphy_vs_mcmc/fixRootMCMC_not_cond.xml"],
        "LPhy vs MCMC, 100 taxa, root age fixed at 3 (SI)"),
    "validation_fix4LeafStem": (
        [REPO / "outputs/validation/lphy_vs_mcmc/fix4LeafStemMCMC.xml",
         REPO / "outputs/validation/lphy_vs_mcmc/fix4LeafStemMCMC_not_cond.xml"],
        "LPhy vs MCMC, 4 taxa, stem age fixed at 3 (Fig. S5)"),
    "validation_fix4LeafRoot": (
        [REPO / "outputs/validation/lphy_vs_mcmc/fix4LeafRootMCMC.xml",
         REPO / "outputs/validation/lphy_vs_mcmc/fix4LeafRootMCMC_not_cond.xml"],
        "LPhy vs MCMC, 4 taxa, root age fixed at 3 (Fig. S5)"),
    "validation_calibration_prior": (
        [REPO / "outputs/validation/calibration_prior/test_calibration_prior.xml"],
        "Calibration prior, ten nested and overlapping-interval clades on 11 taxa (Fig. S6)"),
    "well_calibrated_fixRoot": (
        [SCRIPTS / "validation/ade_gamma_well_calibrated_study/lphyScripts/adeGammaFixRoot.lphy"],
        "Well-calibrated study, root calibrated (Fig. S7a)"),
    "well_calibrated_fixStem": (
        [SCRIPTS / "validation/ade_gamma_well_calibrated_study/lphyScripts/adeGammaFixStem.lphy"],
        "Well-calibrated study, stem age 3.2 (Fig. S7b)"),
}


class Clade:
    def __init__(self, taxa, name=None, lower=None, upper=None):
        self.taxa = frozenset(taxa)
        self.name, self.lower, self.upper = name, lower, upper

    def key(self):
        return (self.taxa, self.lower, self.upper)


# ------------------------------------------------------------------ LPhy

LIST = re.compile(r"^\s*(\w+)\s*=\s*\[(.*?)\]\s*;", re.S | re.M)
CALIBRATION = re.compile(r"^\s*(\w+)\s*=\s*calibration\(([^)]*)\)\s*;", re.M)


def lphy_calibrations(text):
    """Calibrations of an LPhy model: name -> (taxa variable, lower, upper), in the order of the
    ConditionedMRCAPrior. Taxa lists are read where they are literal lists."""
    lists = {m.group(1): re.findall(r'"([^"]*)"', m.group(2)) for m in LIST.finditer(text)}
    cals = []
    for m in CALIBRATION.finditer(text):
        args = dict(a.split("=", 1) for a in (x.strip() for x in m.group(2).split(",")) if "=" in a)
        var = args["taxa"].strip()
        cals.append((var.removeprefix("taxa_"), lists.get(var), float(args["lower"]), float(args["upper"])))
    return cals


def from_lphy(path):
    text = path.read_text()
    clades = [Clade(taxa, name, lo, up) for name, taxa, lo, up in lphy_calibrations(text)]
    if any(c.taxa == frozenset() for c in clades):
        raise ValueError(f"{path}: a calibration's taxa are not a literal list")
    taxa = frozenset().union(*(c.taxa for c in clades))
    # n=... larger than the calibrated taxa: LPhy names the other taxa 0, 1, ..., n - k - 1
    n = re.search(r"~\s*Calibrated\w+\([^;]*\bn\s*=\s*(\d+)", text)
    if n is None:
        raise ValueError(f"{path}: no calibrated tree with a number of taxa (n=...)")
    if int(n.group(1)) > len(taxa):
        taxa |= {str(i) for i in range(int(n.group(1)) - len(taxa))}
    return taxa, clades


# ------------------------------------------------------------------ BEAST XML

def local(tag):
    return tag.rsplit("}", 1)[-1]


def value_of(el, name):
    """A real input given as an attribute, or as a child element with a value attribute."""
    if el.get(name) is not None:
        return float(el.get(name))
    for c in el:
        if local(c.tag) == name:
            return float(c.get("value") if c.get("value") is not None else c.text)
    return None


def from_xml(path):
    root = ET.parse(path).getroot()
    by_id = {el.get("id"): el for el in root.iter() if el.get("id")}

    def taxa_of(ts):
        if ts is None:
            return None
        if isinstance(ts, str):
            ts = by_id[ts.lstrip("@")]
        if ts.get("idref"):
            ts = by_id[ts.get("idref")]
        names = set()
        for c in ts:
            t = local(c.tag)
            if t == "taxon":
                names.add(c.get("idref") or c.get("id"))
            elif t in ("taxonset", "taxa"):
                names |= taxa_of(c)
        return frozenset(names)

    all_taxa = frozenset(s.get("taxon") for s in root.iter() if local(s.tag) == "sequence" and s.get("taxon"))
    if not all_taxa:   # sample-from-prior XMLs: the taxa of the tree's taxon set
        for el in root.iter():
            if el.get("spec", "").endswith("TaxonSet") and local(el.tag) in ("taxonset", "taxa"):
                all_taxa |= taxa_of(el)

    # Names and bounds of the LPhy model in the XML's header (LPhyBEAST writes it there), matched
    # to clades by their taxa. A calibration whose taxa are not a literal list (e.g. D.getTaxaNames())
    # is on all taxa.
    with open(path) as fh:
        m = re.search(r"<!--(.*?)-->", fh.read(200_000), re.S)
    lphy = {}
    for var, taxa, lo, up in lphy_calibrations(m.group(1) if m else ""):
        lphy[frozenset(taxa) if taxa else all_taxa] = (var, lo, up)

    clades = {}   # taxa -> Clade

    def add(taxa, name, lo, up):
        c = clades.setdefault(taxa, Clade(taxa, name))
        # name: the root's is "root"; else a TaxonSet's (TaxonSetN -> cladeN, as in the paper)
        # before an MRCAPrior's id
        if name == "root" or (name and name.startswith("TaxonSet") and c.name != "root") or c.name is None:
            c.name = name
        if lo is not None:
            if c.lower is not None and (c.lower, c.upper) != (lo, up):
                raise ValueError(f"{path}: two sets of bounds for clade {c.name}")
            c.lower, c.upper = lo, up

    for el in root.iter():
        spec = el.get("spec", "")
        if spec.endswith("CalibrationCladePrior"):
            taxa = taxa_of(el.get("taxa") or next(c for c in el if local(c.tag) == "taxa"))
            add(taxa, None, value_of(el, "lowerAge"), value_of(el, "upperAge"))
        elif spec.endswith("MRCAPrior") and el.get("monophyletic", "false") == "true":
            ts = el.get("taxonset") or next(c for c in el if local(c.tag) == "taxonset")
            taxa = taxa_of(ts)
            distr = next((c for c in el if local(c.tag) == "distr"), None)
            lo = up = None
            if distr is not None and distr.get("spec", "").endswith("Uniform"):
                lo, up = value_of(distr, "lower"), value_of(distr, "upper")
            name = el.get("id", "").removesuffix(".prior")
            add(taxa, "root" if taxa == all_taxa else name, lo, up)
        elif local(el.tag) == "calibrations" and (el.get("spec", "").endswith("TaxonSet") or el.get("idref")):
            add(taxa_of(el), el.get("id") or el.get("idref"), None, None)

    for taxa, c in clades.items():
        hit = lphy.get(taxa)
        if hit:   # the LPhy model's name for the clade, and its bounds where the XML has no interval
            var, lo, up = hit
            c.name = var
            if c.lower is None:
                c.lower, c.upper = lo, up
        if c.name and re.fullmatch(r"TaxonSet(\d+)", c.name):
            c.name = "clade" + c.name[len("TaxonSet"):]
        if c.lower is None:
            raise ValueError(f"{path}: no bounds for clade {c.name}")
    return all_taxa, list(clades.values())


# ------------------------------------------------------------------ Newick

def newick(all_taxa, clades):
    clades = sorted(clades, key=lambda c: (-len(c.taxa), c.name or ""))
    for i, a in enumerate(clades):
        for b in clades[i + 1:]:
            if a.taxa & b.taxa and not b.taxa <= a.taxa:
                raise ValueError(f"clades {a.name} and {b.name} overlap without nesting")
    top = next((c for c in clades if c.taxa == all_taxa), None)

    def children_of(parent_taxa, candidates):
        kids, covered = [], set()
        for c in candidates:   # largest first: the first that fits is a child, the rest nest in it
            if c.taxa < parent_taxa and not (c.taxa & covered):
                kids.append(c)
                covered |= c.taxa
        return kids, sorted(parent_taxa - covered)

    def write(taxa, clade):
        inner = [c for c in clades if c.taxa < taxa]
        kids, free = children_of(taxa, inner)
        parts = [write(k.taxa, k) for k in kids] + free
        if clade is None:
            ann = "[&virtualRoot=true]"
        else:
            ann = f"[&name={clade.name},lower={clade.lower:g},upper={clade.upper:g}]"
        return "(" + ",".join(parts) + ")" + ann

    for t in all_taxa:
        if re.search(r"[\s,():;\[\]']", t):
            raise ValueError(f"taxon name {t!r} cannot be written unquoted")
    return write(all_taxa, top) + ";"


def read_source(src):
    return from_lphy(src) if src.suffix == ".lphy" else from_xml(src)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="compare the existing files with the XMLs; write nothing")
    ap.add_argument("--verify", action="store_true", help="read the files back with CalibrationForestParser (Java)")
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    bad = 0
    expected = {}
    for name, (sources, desc) in ANALYSES.items():
        trees = set()
        for src in sources:
            all_taxa, clades = read_source(src)
            trees.add(newick(all_taxa, clades))
            expected[f"{name}.newick"] = (len(all_taxa), {(c.name, c.lower, c.upper, ",".join(sorted(c.taxa)))
                                                          for c in clades})
        if len(trees) != 1:
            print(f"{name}: the sources disagree on the calibrations", file=sys.stderr)
            bad += 1
            continue
        tree = trees.pop()
        path = OUT / f"{name}.newick"
        if args.check:
            same = path.exists() and path.read_text().strip() == tree
            print(f"{'ok' if same else 'DIFFERS':8s}{path.name}")
            bad += not same
        else:
            path.write_text(tree + "\n")
            n = tree.count("name=")
            print(f"{path.relative_to(REPO)}: {n} calibrations, {len(all_taxa)} taxa  ({desc}; from {len(sources)} "
                  f"file{'s' if len(sources) > 1 else ''})")
    if args.verify:
        bad += verify(expected)
    sys.exit(1 if bad else 0)


def verify(expected):
    """Parse every tree with CalibrationForestParser and compare with the clades of the XMLs."""
    moddir = os.environ.get("MODDIR", "/opt/calibratedcpp/moddir")
    files = [str(OUT / f) for f in expected]
    out = subprocess.run(["java", "--module-path", moddir, "--add-modules", "ALL-MODULE-PATH",
                          str(HERE / "CheckConstraintTrees.java"), *files],
                         check=True, capture_output=True, text=True).stdout
    parsed, current = {}, None
    for line in out.splitlines():
        if line.startswith("# "):
            current, ntaxa = line[2:].split("\t")
            parsed[current] = (int(ntaxa.split()[0]), set())
        else:
            name, lo, up, taxa = line.split("\t")
            parsed[current][1].add((name, float(lo), float(up), taxa))
    print("\nRead back with CalibrationForestParser (BEAUti's Calibration Manager):")
    bad = 0
    for f, (ntaxa, clades) in expected.items():
        ok = parsed.get(f) == (ntaxa, clades)
        bad += not ok
        print(f"  {'ok' if ok else 'DIFFERS':8s}{f}: {len(clades)} clades with their bounds, {ntaxa} taxa")
    return bad


if __name__ == "__main__":
    main()
