#!/usr/bin/env python3
"""Age of one clade under conditionOnCalibrations=true vs false.

2 rows (sample from prior / with data) x 3 columns (joint, de Vries and Beck, uniform
calibration priors). Each panel overlays the calibrated and the regular tree prior as
filled KDEs, with the K-Pg boundary marked.

Ages are read from the .trees files rather than the traces: BEAST only logs mrca.age()
for calibrated clades, and crown Primates is not calibrated in these runs.

Self-contained: everything it needs is in this file.

Usage:
    python3 plot_posterior_condCal.py                     # grid-codon-deepcal, Primates
    python3 plot_posterior_condCal.py Colobinae
    python3 plot_posterior_condCal.py [--dataset=NAME] [--format=pdf] [CLADE]
"""

import os
import re
import sys
import xml.etree.ElementTree as ET

import matplotlib.pyplot as plt
# Helvetica and the other settings shared by all paper figures (scripts/paper.mplstyle)
import pathlib as _pathlib
plt.style.use(next(p / "paper.mplstyle" for p in _pathlib.Path(__file__).resolve().parents
                   if (p / "paper.mplstyle").exists()))
import numpy as np
from scipy.stats import gaussian_kde

BASE = os.path.dirname(os.path.abspath(__file__))
XML_ROOT = os.path.join(BASE, "xmls")

MODELS = ["calibrationPrior", "suggestedPrior", "uniformPrior"]
MODEL_LABELS = {
    "calibrationPrior": "Joint (Beta-LogNormal) calibration prior",
    "suggestedPrior": "de Vries and Beck independent calibration priors",
    "uniformPrior": "Uniform independent calibration priors",
}
# Wrapped labels for panel titles at the printed size.
SHORT_LABELS = {
    "calibrationPrior": "Joint (Beta-LogNormal)\ncalibration prior",
    "suggestedPrior": "de Vries and Beck independent\ncalibration priors",
    "uniformPrior": "Uniform independent\ncalibration priors",
}
TEXTWIDTH_IN = 6.24   # \textwidth of main.tex (A4, 1in margins)
PAPER_RC = {"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
            "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.5,
            "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
            "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42}
BLUE, ORANGE = "#1f77b4", "#ff7f0e"
BOUNDARY = 66.0
COLOURS = {"true": BLUE, "false": ORANGE}
COND_LABELS = {"true": "Calibrated tree prior", "false": "Regular tree prior"}
ROWS = [("sample from prior", True), ("with data", False)]

# One entry per alignment analysed. "suffix" is appended to the model name in every
# file stem, "cond" gives the conditionOnCalibrations=false marker, and "prior" is the
# folder of sample-from-prior runs (None when that dataset has none).
# The grid runs name the calibration scheme as an infix instead of a prefix, and their
# posterior chains carry a "-combined" tag that the sample-from-prior ones do not.
GRID_MODELS = {"calibrationPrior": "", "suggestedPrior": "_suggested",
               "uniformPrior": "_uniform"}


def _grid(alignment, xmls="", post="grid/data", prior="grid/data"):
    return {"post": post, "prior": prior,
            "xmls": xmls, "suffix": alignment,
            "pattern": "primates{suffix}{model}{cond}", "models": GRID_MODELS,
            "post_suffix": "-combined", "xml_suffix": "-rep1",
            "cond": {"true": "", "false": "_condFalse"}}


DATASETS = {
    "grid-codon-deepcal": _grid("_codon_deepCal", "", post="../../outputs/primates/combined", prior="../../outputs/primates/data"),
}
DATASET = os.environ.get("PRIMATES_DATASET", "grid-codon-deepcal")


def use(name):
    """Switch the dataset every path below refers to."""
    global DATASET, D, POST_DATA, PRIOR_DATA, XMLS
    if name not in DATASETS:
        raise SystemExit("unknown dataset %r; known: %s" % (name, ", ".join(DATASETS)))
    DATASET = name
    D = DATASETS[name]
    POST_DATA = os.path.join(BASE, D["post"])
    PRIOR_DATA = os.path.join(BASE, D["prior"]) if D["prior"] else None
    XMLS = os.path.join(XML_ROOT, D["xmls"])


def has_prior_runs():
    return D["prior"] is not None


def base_stem(model, cond):
    """The run name without the tag that distinguishes prior/posterior/combined files."""
    return D.get("pattern", "{model}{suffix}{cond}").format(
        model=D.get("models", {}).get(model, model), suffix=D["suffix"],
        cond=D["cond"][cond])


def stem(model, cond, prior_only=False):
    return base_stem(model, cond) + (
        "-fromPrior" if prior_only else D.get("post_suffix", ""))


def trees_path(model, cond, prior_only=False):
    if prior_only and not has_prior_runs():
        return ""
    return os.path.join(PRIOR_DATA if prior_only else POST_DATA,
                        stem(model, cond, prior_only) + ".trees")


# ------------------------------------------------------------- clade names

_CLADE_RE = re.compile(r"^\s*([A-Za-z_]+) = \[(.*?)\];", re.S | re.M)


def clade_names():
    """{frozenset(taxa): clade name} from the LPhy headers of the calibrationPrior XMLs.

    Names for uncalibrated clades (Primates, Colobinae, ...) only appear in the
    clade_names.lphy, so both it and the current dataset's XML are read.
    """
    names = {}
    own = os.path.join(XMLS, base_stem("calibrationPrior", "true")
                       + D.get("xml_suffix", "") + ".xml")
    for path in dict.fromkeys([os.path.join(BASE, "clade_names.lphy"), own]):
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            head = fh.read(20000)
        comment = head[head.find("<!--"):head.find("-->")] if "<!--" in head else head
        for name, body in _CLADE_RE.findall(comment):
            taxa = frozenset(re.findall(r'"([^"]+)"', body))
            if taxa:
                names[taxa] = name
    # the root clade is defined via D.getTaxaNames() in LPhy, so it has no literal list
    root = ET.parse(own).getroot()
    for el in root.iter():
        if el.get("id") == "TaxonSet":
            allt = frozenset(t.get("idref") or t.get("id")
                             for t in el.iter() if t.tag == "taxon")
            names.setdefault(allt, "Euarchontoglires")
    return names


# ------------------------------------------- clade ages from a .trees file

_STRIP_META = re.compile(r"\[[^\]]*\]")


def _mrca_height(newick, targets):
    """Height of the MRCA of `targets` in an ultrametric newick string.

    Post-order walk carrying (number of targets below, node height). The first
    node holding all of them is the MRCA.
    """
    pos = 0
    n = len(newick)
    found = [None]

    def node():
        nonlocal pos
        if newick[pos] == "(":
            pos += 1
            count, height = 0, 0.0
            while True:
                c, h, blen = node()
                count += c
                height = max(height, h + blen)
                if newick[pos] == ",":
                    pos += 1
                    continue
                break
            pos += 1  # ')'
        else:
            start = pos
            while pos < n and newick[pos] not in "(),:":
                pos += 1
            label = newick[start:pos].strip()
            count = 1 if label in targets else 0
            height = 0.0
        blen = 0.0
        if pos < n and newick[pos] == ":":
            pos += 1
            start = pos
            while pos < n and newick[pos] not in "(),;":
                pos += 1
            blen = float(newick[start:pos])
        if found[0] is None and count == len(targets):
            found[0] = height
        return count, height, blen

    node()
    return found[0]


def clade_age_trace(trees_path, taxa, burnin=0.1):
    """Posterior sample of the MRCA age of `taxa`, read straight from a .trees file.

    Needed because BEAST only logs mrca.age() for clades that carry a calibration,
    and the clades of interest here (e.g. crown Primates) are not always calibrated.
    Nothing is cached: the file is re-read on every call.
    """
    import numpy as np

    translate, ages, targets = {}, [], None
    with open(trees_path) as fh:
        in_translate = False
        for line in fh:
            s = line.strip()
            if s.startswith("Translate"):
                in_translate = True
                continue
            if in_translate:
                if s.startswith("tree ") or s == ";":
                    in_translate = False
                else:
                    num, taxon = s.rstrip(",;").split()
                    translate[num] = taxon
            if s.startswith("tree "):
                if targets is None:
                    inv = {v: k for k, v in translate.items()}
                    targets = {inv.get(t, t) for t in taxa}
                nwk = _STRIP_META.sub("", s[s.index("=") + 1:]).strip().rstrip(";")
                ages.append(_mrca_height(nwk, targets))
    ages = np.asarray(ages, dtype=float)
    return ages[int(len(ages) * burnin):]


def set_shared_xlim(axes, samples, tail=0.025, pad=0.03):
    """Give every panel the same x range, trimmed to the bulk of `samples`.

    The default keeps every 95% HPD in the figure fully visible and clips only
    what lies outside it; without trimming, one long tail (the suggested MRCA
    prior reaches ~260 Ma) squeezes all six panels into the left third.
    """
    if not len(samples):
        return
    lo = min(np.quantile(s, tail) for s in samples)
    hi = max(np.quantile(s, 1 - tail) for s in samples)
    span = hi - lo
    for row in axes:
        for ax in row:
            ax.set_xlim(lo - pad * span, hi + pad * span)


# ------------------------------------------------------------------ figure

def panel(ax, model, prior_only, taxa, clade):
    """Draw one panel; return the age samples it plotted, for shared axis limits."""
    drawn = []
    for cond in ("true", "false"):
        path = trees_path(model, cond, prior_only)
        if not os.path.exists(path):
            continue
        ages = clade_age_trace(path, taxa)
        if len(ages) < 20 or ages.std() < 1e-9:
            continue
        grid = np.linspace(ages.min(), ages.max(), 500)
        dens = gaussian_kde(ages)(grid)
        ax.plot(grid, dens, color=COLOURS[cond], lw=1.0, label=COND_LABELS[cond])
        ax.fill_between(grid, dens, color=COLOURS[cond], alpha=0.25)
        drawn.append(ages)

    if not drawn:
        ax.text(0.5, 0.5, "no runs yet", ha="center", va="center",
                transform=ax.transAxes, color="grey")
        return drawn

    ax.axvline(BOUNDARY, color="k", ls="--", lw=0.8,
               label="K-Pg boundary (%g Ma)" % BOUNDARY)
    return drawn


def main():
    fmt = "pdf"
    for i, a in enumerate(sys.argv):
        if a.startswith("--format="):
            fmt = sys.argv.pop(i).split("=", 1)[1]
            break
    if len(sys.argv) > 1 and sys.argv[1].startswith("--dataset="):
        use(sys.argv.pop(1).split("=", 1)[1])
    clade = sys.argv[1] if len(sys.argv) > 1 else "Primates"
    names = clade_names()
    match = [t for t, n in names.items() if n == clade]
    if not match:
        sys.exit("unknown clade %r; known: %s" % (clade, ", ".join(sorted(names.values()))))
    taxa = match[0]

    # Drawn at the printed width (\textwidth of main.tex = 6.24in), so these font
    # sizes are the sizes on the page.
    plt.rcParams.update(PAPER_RC)
    rows = [r for r in ROWS if has_prior_runs() or not r[1]]
    fig, axes = plt.subplots(len(rows), len(MODELS), squeeze=False, sharex=True,
                             figsize=(TEXTWIDTH_IN, 1.75 * len(rows) + 0.55),
                             layout="constrained")
    drawn = []
    for r, (row_label, prior_only) in enumerate(rows):
        for c, model in enumerate(MODELS):
            ax = axes[r][c]
            drawn += panel(ax, model, prior_only, taxa, clade)
            if r == 0:
                ax.set_title(SHORT_LABELS[model])
            if r == len(rows) - 1:
                ax.set_xlabel("%s age (Ma)" % clade)
        axes[r][0].set_ylabel("Posterior density" if not prior_only else "Prior density")

    set_shared_xlim(axes, drawn)
    handles, labels = next((ax.get_legend_handles_labels() for ax in axes.flat
                            if ax.get_legend_handles_labels()[0]), ([], []))
    # one legend in a row along the bottom: no panel has a free corner for it
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False)

    os.makedirs(os.path.join(BASE, "figures"), exist_ok=True)
    out = os.path.join(BASE, "figures", "%s_%s_age.%s" % (DATASET, clade, fmt))
    fig.savefig(out, dpi=300)
    print("wrote", out)


use(DATASET)

if __name__ == "__main__":
    main()
