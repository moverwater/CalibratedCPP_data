#!/usr/bin/env python3
"""Recompute the numbers quoted in the text of "Unbiased Molecular Clock Dating with Fossil Calibrations".

Each line gives a quantity, the value the text states, the value computed from the data in
this repository, and whether the two agree at the precision the text gives:

    python3 paper_numbers.py            # everything
    python3 paper_numbers.py felids     # one section: benchmarks, felids, primates, validation

Exits with status 1 if any number disagrees. Runs in about a minute; it reads the felid
chains, the combined primate traces and tree logs, the benchmark tables and the XMLs.

Inputs (all relative to this script):
  validation/heled-and-drummond_validation_and_benchmark/{benchmark_results,scaling_benchmark}.csv
  validation/phylodata_calibration_forests/benchmark_results.csv
  ../outputs/felids/reruns/          the five chains of each felid analysis
  ../outputs/primates/{data,combined}/
  ../outputs/validation/lphy_vs_mcmc/
  cats/xmls/, primates/xmls/          alignment lengths
"""

import glob
import math
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.spatial.distance import jensenshannon
from scipy.stats import gaussian_kde

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE / "primates"))
sys.dont_write_bytecode = True
from check_ess import ess  # noqa: E402  (BEAST/Tracer ESS)

RESULTS = []


def report(section, quantity, text, value, ok):
    RESULTS.append(ok)
    mark = "ok" if ok else "DIFFERS"
    print(f"  {mark:8s}{quantity:62s} text: {text:16s} computed: {value}")


def agrees(computed, stated):
    """True if `computed` rounds to `stated` at the number of decimals `stated` is written with."""
    stated = str(stated)
    decimals = len(stated.split(".")[1]) if "." in stated else 0
    return round(computed, decimals) == float(stated)


def hpd(x, mass=0.95):
    """Shortest interval holding `mass` of the samples."""
    x = np.sort(np.asarray(x))
    k = int(math.floor(mass * len(x)))
    widths = x[k:] - x[:len(x) - k]
    i = int(np.argmin(widths))
    return x[i], x[i + k]


def read_trace(path):
    return pd.read_csv(path, sep="\t", comment="#").dropna(axis=1, how="all")


def alignment_lengths(xml):
    """Number of sites of every alignment in a BEAST XML, by alignment id."""
    out = {}
    for el in ET.parse(xml).getroot().iter():
        seqs = [s for s in el if s.tag == "sequence"]
        if seqs:
            out[el.get("id")] = len(re.sub(r"\s", "", seqs[0].get("value")))
    return out


# ---------------------------------------------------------------- benchmarks

def benchmarks():
    print("Benchmarks (Results, Fig. 2)")
    d = HERE / "validation" / "heled-and-drummond_validation_and_benchmark"
    b = pd.read_csv(d / "benchmark_results.csv")
    b["method"] = b["Benchmark"].str.split(".").str[-1]
    t = b.pivot(index="Param: nCalibrations", columns="method", values="Score")  # microseconds
    speedup = t.loc[6, "measureHeledAndDrummond"] / t.loc[6, "measureCPP"]
    report("bench", "speed-up over Heled and Drummond, k = 6 calibrations", "4e7",
           f"{speedup:.2g}", round(speedup, -7) == 4e7)
    ms = t.loc[64, "measureCPP"] / 1000
    report("bench", "Calibrated CPP time with all 64 cherries calibrated (ms)", "0.2", f"{ms:.3f}", agrees(ms, "0.2"))

    s = pd.read_csv(d / "scaling_benchmark.csv")
    s["model"] = s["Benchmark"].str.split(".").str[-1]
    at500 = s[s["Param: nLeaves"] == 500].set_index("model")["Score"]
    rates = ", ".join(f"{m} {1e6 / v:,.0f}" for m, v in at500.items())
    per_s = 1e6 / at500["bd"]
    report("bench", "likelihoods per second, 500 leaves, constant rates (bd)", "about 150,000",
           f"{per_s:,.0f}  (all models: {rates})", 125_000 <= per_s <= 175_000)
    per_s = 1e6 / at500["gammaCold"]
    report("bench", "likelihoods per second, 500 leaves, gamma longevities", "about 1000",
           f"{per_s:,.0f}", 750 <= per_s <= 1250)

    p = pd.read_csv(HERE / "validation" / "phylodata_calibration_forests" / "benchmark_results.csv")
    p = p[p["error"].isna()] if "error" in p else p
    report("bench", "calibration scenarios in the meta-analysis", "93", len(p), len(p) == 93)
    X = p[["taxa", "clade_taxa", "complexity"]].to_numpy(float)
    y = p["p50_us"].to_numpy()
    coeffs, _ = nnls(X / y[:, None], np.ones(len(y)))   # as validation/phylodata_calibration_forests/plot_benchmark.py
    pred = X @ coeffs
    r2 = 1 - np.sum((np.log(y) - np.log(pred)) ** 2) / np.sum((np.log(y) - np.log(y).mean()) ** 2)
    report("bench", "variance in log time explained by the regression (%)", "98", f"{100 * r2:.1f}", agrees(100 * r2, "98"))
    med = np.median(y)
    report("bench", "median time per likelihood computation (us)", "31", f"{med:.1f}", agrees(med, "31"))
    slow = p.loc[p["p50_us"].idxmax()]
    report("bench", "slowest scenario: taxa, calibrations", "1080, 50",
           f"{int(slow.taxa)}, {int(slow.calibrations)}", (slow.taxa, slow.calibrations) == (1080, 50))
    report("bench", "slowest scenario: time (ms)", "1.8", f"{slow.p50_us / 1000:.2f}", agrees(slow.p50_us / 1000, "1.8"))
    rest = p.drop(slow.name)["p50_us"].max() / 1000
    report("bench", "every other scenario below 1 ms (slowest of the rest, ms)", "< 1", f"{rest:.2f}", rest < 1)


# ---------------------------------------------------------------- felids

FELID_RUNS = OUT / "felids" / "reruns"
FELID_ANALYSES = {   # data setting -> (calibrated, regular) analysis
    "prior": ("cats-sample_from_prior_uniform_mrca_b3", "cats-sample_from_prior_uniform_mrca_not_conditioned_b3"),
    "half": ("cats-half_uniform_mrca_b3", "cats-half_uniform_mrca_not_conditioned_b3"),
    "full": ("cats-full_uniform_mrca_b3", "cats-full_uniform_mrca_not_conditioned_b3"),
}
FELID_BURNIN = 0.4
CLADES = ["mrca.age(TaxonSet1)", "mrca.age(TaxonSet2)", "mrca.age(TaxonSet3)"]


def felid_chains(stem):
    return [read_trace(p) for p in sorted(FELID_RUNS.glob(f"{stem}-rep*.log"))]


def felid_pooled(stem):
    return pd.concat([c.iloc[int(len(c) * FELID_BURNIN):] for c in felid_chains(stem)], ignore_index=True)


def jsd(a, b):
    """As cats/plot_output.py: KDEs on 1000 points, base-2 JS divergence."""
    grid = np.linspace(min(a.min(), b.min()), max(a.max(), b.max()), 1000)
    p, q = gaussian_kde(a)(grid), gaussian_kde(b)(grid)
    return jensenshannon(p / p.sum(), q / q.sum(), base=2.0) ** 2


def felids():
    print("Felids (Results and Methods)")
    xml = HERE / "cats" / "xmls"
    full = alignment_lengths(xml / "cats-full_uniform_mrca_b3.xml")
    half = alignment_lengths(xml / "cats-half_uniform_mrca_b3.xml")
    report("felids", "sites in the full alignment", "60,282", f"{max(full.values()):,}", max(full.values()) == 60282)
    report("felids", "sites in the half alignment", "30,141", f"{max(half.values()):,}", max(half.values()) == 30141)

    pooled = {s: felid_pooled(s) for pair in FELID_ANALYSES.values() for s in pair}
    for setting, text in (("prior", "0.016"), ("half", "0.019"), ("full", "0.007")):
        cal, reg = FELID_ANALYSES[setting]
        values = [jsd(pooled[cal][c].to_numpy(), pooled[reg][c].to_numpy()) for c in CLADES]
        report("felids", f"JS divergence, clade 1, {setting} (clades 2, 3: "
               f"{values[1]:.4f}, {values[2]:.4f})", text, f"{values[0]:.4f}", agrees(values[0], text))
    for i, (stem, text) in enumerate(zip(FELID_ANALYSES["prior"], ("7.8", "7.2"))):
        m = pooled[stem][CLADES[0]].median()
        prior = ("calibrated", "regular")[i]
        report("felids", f"prior median age of clade 1, {prior} tree prior (Ma)", text, f"{m:.2f}", agrees(m, text))

    # ESS of every parameter, two ways: Tracer's estimate on the pooled (concatenated) chains,
    # as primates/check_ess.py does for the primates, and the sum of the five chains' ESS.
    pooled_low, summed_low = (np.inf, None, None), (np.inf, None, None)
    for stem, df in pooled.items():
        chains = [c.iloc[int(len(c) * FELID_BURNIN):] for c in felid_chains(stem)]
        for col in df.columns.drop("Sample"):
            e = ess(df[col].to_numpy())
            if e is None:
                continue
            summed = sum(ess(c[col].to_numpy()) or 0 for c in chains)
            pooled_low = min(pooled_low, (e, col, stem))
            summed_low = min(summed_low, (summed, col, stem))
    report("felids", f"lowest ESS of pooled chains (Tracer): {pooled_low[1]}, {pooled_low[2]}", ">= 170",
           f"{pooled_low[0]:.0f}", pooled_low[0] >= 170)
    report("felids", f"lowest ESS summed over the five chains: {summed_low[1]}, {summed_low[2]}", ">= 500",
           f"{summed_low[0]:.0f}", summed_low[0] >= 500)

    # Burn-in: iterations each chain with sequence data took to reach the posterior mass,
    # i.e. until its log posterior first exceeds the 1% quantile of the pooled post-burn-in values.
    reach = []
    for setting in ("half", "full"):
        for stem in FELID_ANALYSES[setting]:
            floor = pooled[stem]["posterior"].quantile(0.01)
            for c in felid_chains(stem):
                reach.append(c["Sample"][c["posterior"] > floor].iloc[0])
    report("felids", "longest time to reach the posterior (iterations)", "up to 3e6",
           f"{max(reach):.2g}  (median {np.median(reach):.2g})", max(reach) <= 4e6)
    n = {s: len(felid_chains(s)) for pair in FELID_ANALYSES.values() for s in pair}
    lengths = {int(c["Sample"].iloc[-1]) for pair in FELID_ANALYSES.values() for s in pair for c in felid_chains(s)}
    report("felids", "chains per analysis; iterations per chain", "5; 1e7",
           f"{sorted(set(n.values()))}; {sorted(lengths)}", set(n.values()) == {5} and lengths == {10**7})


# ---------------------------------------------------------------- primates

PRIM_DATA = OUT / "primates" / "data"
PRIM_COMB = OUT / "primates" / "combined"
SCHEMES = {"joint": "", "de Vries and Beck": "_suggested", "uniform": "_uniform"}
TREE_PRIORS = {"calibrated": "", "regular": "_condFalse"}
KPG = 66.0


def prim_stem(scheme, prior):
    return f"primates_codon_deepCal{SCHEMES[scheme]}{TREE_PRIORS[prior]}"


def samples(path):
    with open(path) as fh:
        rows = [l for l in fh if l.strip() and not l.startswith("#")][1:]
    return rows


def distinct_chains(stem):
    """Replicates of one analysis, leaving out any that repeats another (same seed), as
    primates/run_logcombiner.sh does: longest first, a chain identical to a kept one
    over the samples both have is a copy."""
    reps = {int(re.search(r"-rep(\d+)\.log$", p).group(1)): samples(p)
            for p in glob.glob(str(PRIM_DATA / f"{stem}-rep*.log"))}
    kept = {}
    for r, rows in sorted(reps.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if not any(rows[:len(k)] == k[:len(rows)] for k in kept.values()):
            kept[r] = rows
    return {r: int(float(rows[-1].split("\t")[0])) for r, rows in sorted(kept.items())}


def primates():
    print("Primates (Results, Discussion and Methods)")
    import plot_posterior_condCal as pp   # clade definitions and MRCA ages from .trees
    pp.use("grid-codon-deepcal")
    taxa = next(t for t, name in pp.clade_names().items() if name == "Primates")

    lens = alignment_lengths(HERE / "primates" / "xmls" / "primates_codon_deepCal-rep1.xml")
    parts = sorted(v for k, v in lens.items() if k.startswith("codon_"))
    report("primates", "sites per codon partition", "133,154", ", ".join(f"{v:,}" for v in parts),
           parts == [133154] * 3)
    report("primates", "sites in all", "399,462", f"{sum(parts):,}", sum(parts) == 399462)

    stats = {}
    for scheme in SCHEMES:
        for prior in TREE_PRIORS:
            stem = prim_stem(scheme, prior)
            chains = distinct_chains(stem)
            header = read_trace(PRIM_COMB / f"{stem}-combined.log")
            low = min((e, c) for c in header.columns.drop("Sample")
                      if (e := ess(header[c].to_numpy())) is not None)
            prior_len = int(read_trace(PRIM_DATA / f"{stem}-fromPrior.log")["Sample"].iloc[-1])
            report("primates", f"{scheme}, {prior}: distinct chains, iterations each", "5 of 1e8",
                   f"{len(chains)}: " + " ".join(f"{v / 1e6:.0f}M" for v in chains.values())
                   + f"; prior-only chain {prior_len / 1e6:.0f}M",
                   len(chains) == 5 and set(chains.values()) == {10**8})
            report("primates", f"{scheme}, {prior}: lowest ESS ({low[1]})", ">= 200", f"{low[0]:.0f}", low[0] >= 200)
            # combined trees already have 10% of each chain removed by LogCombiner
            age = pp.clade_age_trace(str(PRIM_COMB / f"{stem}-combined.trees"), taxa, burnin=0.0)
            stats[scheme, prior] = (np.median(age), *hpd(age), np.mean(age > KPG))

    print("    crown Primates age (Ma): median, 95% HPD, P(age > 66 Ma)")
    for (scheme, prior), (m, lo, hi, p) in stats.items():
        print(f"      {scheme + ', ' + prior:32s} {m:5.1f}  {lo:5.1f}-{hi:5.1f}  {p:.3f}")
    meds = [s[0] for s in stats.values()]
    report("primates", "posterior median age, range over six analyses (Ma)", "72-82",
           f"{min(meds):.1f}-{max(meds):.1f}", agrees(min(meds), "72") and agrees(max(meds), "82"))
    ind = [v for k, v in stats.items() if k[0] != "joint"]
    pmin = min(v[3] for v in ind)
    report("primates", "independent priors: lowest P(age > 66 Ma)", ">= 0.98", f"{pmin:.3f}", round(pmin, 2) >= 0.98)
    imed = [v[0] for v in ind]
    report("primates", "independent priors: median range (Ma)", "79-82", f"{min(imed):.1f}-{max(imed):.1f}",
           agrees(min(imed), "79") and agrees(max(imed), "82"))
    for prior, (tm, tlo, thi, tp) in (("calibrated", ("76", "62", "93", "0.91")),
                                      ("regular", ("72", "58", "88", "0.78"))):
        m, lo, hi, p = stats["joint", prior]
        report("primates", f"joint prior, {prior} tree prior: median (Ma)", tm, f"{m:.1f}", agrees(m, tm))
        report("primates", f"joint prior, {prior} tree prior: 95% HPD (Ma)", f"{tlo}-{thi}", f"{lo:.1f}-{hi:.1f}",
               agrees(lo, tlo) and agrees(hi, thi))
        report("primates", f"joint prior, {prior} tree prior: P(age > 66 Ma)", tp, f"{p:.3f}", agrees(p, tp))
    gap = stats["joint", "calibrated"][0] - 56
    report("primates", "gap to the oldest crown-primate fossil, ~56 Ma (Myr)", "around 20", f"{gap:.1f}", 15 <= gap <= 25)

    # Topologies of the six summary trees: primates/compare_rf.py writes the RF matrix
    subprocess.run([sys.executable, str(HERE / "primates" / "compare_rf.py")], check=True,
                   stdout=subprocess.DEVNULL)
    rf = pd.read_csv(HERE / "primates" / "figures" / "grid-codon-deepcal_rf.csv", index_col=0)
    rf_max = int(rf.to_numpy().max())
    report("primates", "largest RF distance among the six summary trees", "0 (same topology)",
           rf_max, rf_max == 0)


# ---------------------------------------------------------------- validation

def validation():
    print("Validation (SI)")
    d = OUT / "validation" / "lphy_vs_mcmc"
    for name in ("fixStem", "fixRoot"):
        n_lphy = sum(1 for l in open(d / f"{name}LPhy.trees") if l.lstrip().startswith("tree "))
        report("validation", f"{name}: trees simulated directly (LPhy)", "10,000", f"{n_lphy:,}", n_lphy == 10000)
        trace = read_trace(d / f"{name}MCMC.log")
        last, step = int(trace["Sample"].iloc[-1]), int(trace["Sample"].iloc[1] - trace["Sample"].iloc[0])
        report("validation", f"{name}: MCMC steps, sampled every", "2e7, 2000", f"{last:.2g}, {step}",
               (last, step) == (2 * 10**7, 2000))
        n = len(trace) - int(0.1 * len(trace))
        kept = len(range(0, n, 5))
        report("validation", f"{name}: MCMC trees kept after 10% burn-in, every fifth", "1801", kept, kept == 1801)
    for name in ("adeGammaFixRoot", "adeGammaFixStem"):
        truth = OUT / "validation" / "ade_gamma_well_calibrated_study" / name / "sim" / f"{name}.log"
        n = len(pd.read_csv(truth, sep="\t"))
        report("validation", f"{name}: well-calibrated study, simulated trees", "200", n, n == 200)


SECTIONS = {"benchmarks": benchmarks, "felids": felids, "primates": primates, "validation": validation}

if __name__ == "__main__":
    for name in sys.argv[1:] or SECTIONS:
        SECTIONS[name]()
        print()
    bad = RESULTS.count(False)
    print(f"{len(RESULTS) - bad} of {len(RESULTS)} numbers agree with the text" + (f"; {bad} differ" if bad else ""))
    sys.exit(1 if bad else 0)
