"""
Compare BEAST MCMC samples vs LPhy direct simulation for the calibration prior.

Usage:
    python calibration_prior_comparison.py

Reads test_calibration_prior.log and lphy_wsim.tsv from outputs/validation/calibration_prior/.

Requires: numpy, scipy, pandas, matplotlib
"""

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
# Helvetica and the other settings shared by all paper figures (scripts/paper.mplstyle)
import pathlib as _pathlib
plt.style.use(next(p / "paper.mplstyle" for p in _pathlib.Path(__file__).resolve().parents
                   if (p / "paper.mplstyle").exists()))
import matplotlib.backends.backend_pdf as pdf_backend

# Inputs are in outputs/validation/calibration_prior/ at the top of the repository; the figure is
# written next to this script.
HERE      = _pathlib.Path(__file__).resolve().parent
DATA_DIR  = HERE.parents[2] / "outputs" / "validation" / "calibration_prior"
BEAST_LOG = DATA_DIR / "test_calibration_prior.log"
LPHY_TSV  = DATA_DIR / "lphy_wsim.tsv"
BURNIN    = 0.10
ALPHA     = 0.05
OUT_PDF   = HERE / "mcmc_vs_lphy_comparison.pdf"

CLADES       = [f"mrca.clade{i}" for i in range(1, 11)]
# TaxonSets in XML are ordered by the LPhy calibration list [c1,c2,c6,c8,c9,c10,c7,c5,c3,c4],
# so clade3→TaxonSet9, clade4→TaxonSet10, clade5→TaxonSet8, clade6→TaxonSet3,
# clade7→TaxonSet7, clade8→TaxonSet4, clade9→TaxonSet5, clade10→TaxonSet6
BEAST_CLADES = [
    "mrca.age(TaxonSet1)",   # clade1
    "mrca.age(TaxonSet2)",   # clade2
    "mrca.age(TaxonSet9)",   # clade3
    "mrca.age(TaxonSet10)",  # clade4
    "mrca.age(TaxonSet8)",   # clade5
    "mrca.age(TaxonSet3)",   # clade6
    "mrca.age(TaxonSet7)",   # clade7
    "mrca.age(TaxonSet4)",   # clade8
    "mrca.age(TaxonSet5)",   # clade9
    "mrca.age(TaxonSet6)",   # clade10
]

# Bounds in clade1…clade10 order (clade1 = root, matching calibrationprior_simulation.r)
LOWER = [10.0, 9.4, 4.8, 4.0, 8.0, 6.8, 1.8, 2.0, 1.7, 1.6]
UPPER = [10.5, 9.6, 5.0, 5.0, 9.5, 8.0, 2.5, 3.2, 2.5, 2.5]

# ── Load data ─────────────────────────────────────────────────────────────────
beast_raw = pd.read_csv(BEAST_LOG, sep="\t", comment="#")
n_burn    = int(len(beast_raw) * BURNIN)
beast     = beast_raw.iloc[n_burn:].reset_index(drop=True)

lphy = pd.read_csv(LPHY_TSV, sep="\t")

# ── Coverage + t-tests ───────────────────────────────────────────────────────
print(f"\n{'Clade':<16} {'BEAST-cov':>9} {'LPhy-cov':>9} {'t p-val':>9} {'t':>5}")
for col, bcol, lo, hi in zip(CLADES, BEAST_CLADES, LOWER, UPPER):
    b = beast[bcol].values
    l = lphy[col].values
    b_cov = np.mean((b >= lo) & (b <= hi))
    l_cov = np.mean((l >= lo) & (l <= hi))
    t_p   = stats.ttest_ind(b, l).pvalue
    print(f"{col:<16} {b_cov:>9.3f} {l_cov:>9.3f} "
          f"{t_p:>9.4f} {'PASS' if t_p > ALPHA else 'FAIL':>5}")

# ── Overlaid density plots ────────────────────────────────────────────────────
# Drawn at its printed size: 0.6\linewidth of the supplement (6.24 in text width), next to the
# calibration forest (Fig. S6a). Each panel names its clade and gives both coverages in the
# upper corner the densities leave empty.
from matplotlib.ticker import MaxNLocator

fig, axes = plt.subplots(5, 2, figsize=(0.6 * 6.24, 4.9), layout="constrained")
fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, hspace=0.04, wspace=0.04)
axes = axes.flatten()
COLORS = {"BEAST MCMC": "#E69F00", "LPhy simulation": "#56B4E9"}

for k, (col, bcol, lo, hi) in enumerate(zip(CLADES, BEAST_CLADES, LOWER, UPPER)):
    ax  = axes[k]
    b   = beast[bcol].values
    l   = lphy[col].values
    b_cov = np.mean((b >= lo) & (b <= hi))
    l_cov = np.mean((l >= lo) & (l <= hi))
    clade_num = col.replace("mrca.clade", "")

    xs = np.linspace(min(b.min(), l.min()), max(b.max(), l.max()), 500)
    dens = {}
    for values, label in [(b, "BEAST MCMC"), (l, "LPhy simulation")]:
        dens[label] = stats.gaussian_kde(values)(xs)
        ax.fill_between(xs, dens[label], alpha=0.35, color=COLORS[label], label=label, linewidth=0)
        ax.plot(xs, dens[label], color=COLORS[label], linewidth=0.8)

    ax.axvline(lo, color="black", linestyle="--", linewidth=0.6)
    ax.axvline(hi, color="black", linestyle="--", linewidth=0.6)

    # Text in the emptier upper corner, with headroom above the curves for it
    top = max(d.max() for d in dens.values())
    ax.set_ylim(0, top * 1.55)
    ax.set_xlim(xs[0], xs[-1])
    edge = len(xs) // 3
    peak = np.maximum(*dens.values())
    right = peak[-edge:].max() < peak[:edge].max()
    ax.text(0.97 if right else 0.03, 0.95,
            f"$\\bf{{Clade~{clade_num}}}$\nBEAST {b_cov:.3f}\nLPhy {l_cov:.3f}",
            transform=ax.transAxes, ha="right" if right else "left", va="top",
            fontsize=6.5, linespacing=1.15, zorder=5,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.9))
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)

fig.supxlabel("Node age", fontsize=7.5)
fig.supylabel("Density", fontsize=7.5)
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside upper center", ncol=2, fontsize=7, frameon=False,
           handlelength=1.2, columnspacing=1.2)
plt.savefig(OUT_PDF)
print(f"\nSaved: {OUT_PDF}")
plt.close("all")
