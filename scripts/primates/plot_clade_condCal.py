#!/usr/bin/env python3
"""Per-clade node ages under conditionOnCalibrations=false vs true.

One point per clade shared by the two summary trees: x = posterior median age
with conditioning off, y = with conditioning on, error bars = 95% HPD. Calibrated
clades are drawn separately from the non-calibrated ones, which are the clades the
question is really about.

Summary trees come from "treeannotator -height CA -topology CCD0".

Usage:
    python3 plot_clade_condCal.py [--dataset=NAME] [--format=pdf]
"""

import os
import sys

import matplotlib.pyplot as plt
# Helvetica and the other settings shared by all paper figures (scripts/paper.mplstyle)
import pathlib as _pathlib
plt.style.use(next(p / "paper.mplstyle" for p in _pathlib.Path(__file__).resolve().parents
                   if (p / "paper.mplstyle").exists()))

sys.dont_write_bytecode = True   # no __pycache__ beside the scripts
import primates_common as pc  # noqa: E402

TEXTWIDTH_IN = 6.24   # \textwidth of main.tex (A4, 1in margins)
PAPER_RC = {"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
            "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
            "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
            "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42}
# Wrapped labels for panel titles at the printed size.
SHORT_LABELS = {
    "calibrationPrior": "Joint (Beta-LogNormal)\ncalibration prior",
    "suggestedPrior": "de Vries and Beck independent\ncalibration priors",
    "uniformPrior": "Uniform independent\ncalibration priors",
}


def panel(ax, model, names):
    t_false = pc.summary_tree_path(model, "false")
    t_true = pc.summary_tree_path(model, "true")
    if not (os.path.exists(t_false) and os.path.exists(t_true)):
        ax.text(0.5, 0.5, "%s\nno condFalse run yet" % pc.MODEL_LABELS[model],
                ha="center", va="center", transform=ax.transAxes, color="grey")
        ax.set_xticks([])
        ax.set_yticks([])
        return

    false = {c[0]: c[1:] for c in pc.parse_summary_tree(t_false)}
    true = {c[0]: c[1:] for c in pc.parse_summary_tree(t_true)}
    calib = set(pc.calibrated_clades(model))
    shared = sorted(set(false) & set(true), key=lambda c: -false[c][0])

    for is_cal, colour, marker, label in [
            (False, "#3b6ea5", "o", "other clades"),
            (True, "#c0392b", "s", "calibrated")]:
        sel = [c for c in shared if (c in calib) == is_cal]
        if not sel:
            continue
        x = [false[c][0] for c in sel]
        y = [true[c][0] for c in sel]
        xerr = [[x[i] - false[c][1] for i, c in enumerate(sel)],
                [false[c][2] - x[i] for i, c in enumerate(sel)]]
        yerr = [[y[i] - true[c][1] for i, c in enumerate(sel)],
                [true[c][2] - y[i] for i, c in enumerate(sel)]]
        ax.errorbar(x, y, xerr=xerr, yerr=yerr, fmt=marker, ms=2.5, color=colour,
                    ecolor=colour, elinewidth=0.6, alpha=0.75, capsize=0, label=label)

    lo = min(min(false[c][1] for c in shared), min(true[c][1] for c in shared))
    hi = max(max(false[c][2] for c in shared), max(true[c][2] for c in shared))
    lo, hi = lo * 0.8, hi * 1.25
    ax.plot([lo, hi], [lo, hi], "k--", lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_title(SHORT_LABELS[model])
    ax.set_xlabel("Median age, regular\ntree prior (Ma)")
    ax.legend(loc="lower right", frameon=False, handletextpad=0.2, borderaxespad=0.2)
    return [(names.get(c, "").replace("_", " + "), false[c][0], true[c][0])
            for c in shared if c in calib]


def label_points(fig, ax, points, size=5.5, gap=6.5):
    """Name the calibrated clades to the left of the diagonal, spread so they don't overlap.

    Labels are stacked in display space with at least `gap` points between them,
    and a thin leader joins each label to its point.
    """
    fig.canvas.draw()
    to_pt = 72.0 / fig.dpi
    pts = sorted(((ax.transData.transform((x, y)), name, x, y) for name, x, y in points),
                 key=lambda p: -p[0][1])
    ys, last = [], None
    for (px, py), *_ in pts:
        y = py * to_pt
        if last is not None and last - y < gap:
            y = last - gap
        ys.append(y)
        last = y
    # shift the stack back up if it ran below its lowest point
    shift = max(0.0, max(p[0][1] * to_pt - y for p, y in zip(pts, ys)) / 2)
    ax_left = ax.get_window_extent().x0 * to_pt
    for ((px, py), name, x, y), ly in zip(pts, ys):
        ly += shift
        lx = max(ax_left + 2, px * to_pt - 14 - 2.9 * len(name))
        ax.annotate(name, (x, y), xytext=(lx - px * to_pt, ly - py * to_pt),
                    textcoords="offset points", fontsize=size, color="#c0392b",
                    ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", color="#c0392b", lw=0.3,
                                    alpha=0.6, shrinkA=0, shrinkB=1.5))


def main():
    fmt = "pdf"
    for i, a in enumerate(sys.argv):
        if a.startswith("--format="):
            fmt = sys.argv.pop(i).split("=", 1)[1]
            break
    if len(sys.argv) > 1 and sys.argv[1].startswith("--dataset="):
        pc.use(sys.argv.pop(1).split("=", 1)[1])
    out = pc.fig_path("%s_clade_ages.%s" % (pc.DATASET, fmt))
    names = pc.clade_names()
    # Drawn at the printed width (\textwidth of main.tex), so these font sizes
    # are the sizes on the page.
    plt.rcParams.update(PAPER_RC)
    fig, axes = plt.subplots(1, len(pc.MODELS), figsize=(TEXTWIDTH_IN, 2.45),
                             layout="constrained")
    labels = [panel(ax, model, names) for ax, model in zip(axes, pc.MODELS)]
    axes[0].set_ylabel("Median age, calibrated\ntree prior (Ma)")
    fig.get_layout_engine().set(w_pad=0.02, wspace=0.02)
    # fix the layout first, so the labels are placed where the points end up
    fig.canvas.draw()
    fig.set_layout_engine("none")
    for ax, pts in zip(axes, labels):
        if pts:
            label_points(fig, ax, pts)
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    print("wrote", out)


if __name__ == "__main__":
    main()
