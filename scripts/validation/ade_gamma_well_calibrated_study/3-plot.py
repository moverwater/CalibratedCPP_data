#!/usr/bin/env python3
"""Summarise and plot the age-dependent-extinction (Gamma lifetime) well-calibrated study.

For every scenario in the output folder it reads the true values (sim/<scenario>.log) and the BEAST logs
(logs/<scenario>-<i>.log), discards the burn-in, and for the speciation rate, the Gamma shape and scale, and the
mean lifetime computes, per replicate, the posterior rank of the true value, the posterior median,
the central 95% interval and the effective sample size. It writes

    <out>/<scenario>/<scenario>_summary.csv            one row per replicate and parameter
    <scenario>_well_calibrated.pdf (this folder)       coverage, rank ECDF and median-vs-truth per parameter

The chains sample R0, shape and scale; the mean lifetime is shape x scale and the speciation rate R0 / mean
lifetime, as in CalibratedAgeDependentExtinctionModel. The script also prints, per parameter, the coverage of the
50% and 95% intervals and the smallest ESS.

    python3 3-plot.py
    python3 3-plot.py --burnin 0.1 --min-ess 200
"""
import argparse
import glob
import os
import pathlib
import re

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import binom, pearsonr

HERE = pathlib.Path(__file__).resolve().parent
plt.style.use(next(p / "paper.mplstyle" for p in HERE.parents if (p / "paper.mplstyle").exists()))
DEFAULT_OUT = HERE / ".." / ".." / ".." / "outputs" / "validation" / "ade_gamma_well_calibrated_study"

PARAMS = [("speciationRate", r"speciation rate $\lambda$"), ("shape", r"shape $k$"), ("scale", r"scale $\theta$"),
          ("meanLifetime", r"mean lifetime $k\theta$")]
ALPHAS = np.linspace(0, 1, 21)


# ------------------------------------------------------------ null bands
def _adjusted_gamma(counts_sim, N, p, prob):
    lower = binom.cdf(counts_sim, N, p[None, :])
    upper = binom.sf(counts_sim - 1, N, p[None, :])
    return np.quantile(np.minimum(lower, upper).min(axis=1), 1.0 - prob)


def ecdf_null_band(N, prob=0.95, n_grid=200, M=2000, seed=0):
    """Simultaneous band for the ECDF of N uniform ranks (Säilynoja et al. 2022)."""
    rng = np.random.default_rng(seed)
    u = np.linspace(1.0 / (n_grid + 1), n_grid / (n_grid + 1), n_grid)
    counts = (rng.random((M, N))[:, None, :] <= u[None, :, None]).sum(axis=2)
    g = _adjusted_gamma(counts, N, u, prob)
    return u, binom.ppf(g, N, u) / N, binom.ppf(1.0 - g, N, u) / N


def coverage_null_band(N, alphas, prob=0.95):
    u, lo, hi = ecdf_null_band(N, prob=prob)
    return np.interp(alphas, u, lo), np.interp(alphas, u, hi)


# ------------------------------------------------------------ per-chain statistics
def ess(x):
    """Effective sample size from the initial positive sequence of autocorrelations (Geyer 1992)."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 4 or np.var(x) == 0:
        return float("nan")
    f = np.fft.rfft(x - x.mean(), 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / (n * np.var(x))
    s, k = 0.0, 1
    while k + 1 < n:
        pair = acf[k] + acf[k + 1]
        if pair <= 0:
            break
        s += pair
        k += 2
    return n / (1 + 2 * s)


def summarise(samples, truth):
    q = np.quantile(samples, [0.025, 0.5, 0.975])
    cover = np.array([np.quantile(samples, (1 - a) / 2) <= truth <= np.quantile(samples, 1 - (1 - a) / 2)
                      for a in ALPHAS])
    return dict(rank=np.mean(samples <= truth), median=q[1], q025=q[0], q975=q[2], ess=ess(samples), cover=cover)


def add_derived(d):
    d["meanLifetime"] = d["shape"] * d["scale"]
    d["speciationRate"] = d["R0"] / d["meanLifetime"]


def load_scenario(sdir, S, burnin):
    truth = pd.read_csv(sdir / "sim" / f"{S}.log", sep="\t")
    add_derived(truth)
    rows, covers = [], {p: [] for p, _ in PARAMS}
    for path in sorted(glob.glob(str(sdir / "logs" / f"{S}-*.log")), key=lambda p: int(re.search(r"-(\d+)\.log$", p).group(1))):
        i = int(re.search(r"-(\d+)\.log$", path).group(1))
        log = pd.read_csv(path, sep="\t", comment="#")
        if len(log) < 10:
            continue
        log = log.iloc[int(np.floor(burnin * len(log))):].copy()
        add_derived(log)
        t = truth.loc[truth["Sample"] == i].iloc[0]
        for p, _ in PARAMS:
            s = summarise(log[p].to_numpy(), float(t[p]))
            covers[p].append(s.pop("cover"))
            rows.append(dict(replicate=i, parameter=p, true=float(t[p]), n_samples=len(log), **s))
    return pd.DataFrame(rows), {p: np.array(c) for p, c in covers.items()}


# ------------------------------------------------------------ figure
def plot(df, covers, title, out_pdf):
    fig, axes = plt.subplots(3, len(PARAMS), figsize=(3.3 * len(PARAMS), 9.5))
    for j, (p, label) in enumerate(PARAMS):
        d = df[df["parameter"] == p].sort_values("replicate")
        N = len(d)

        ax = axes[0, j]
        lo, hi = coverage_null_band(N, ALPHAS)
        ax.fill_between(ALPHAS, lo, hi, color="0.8", alpha=0.6)
        ax.plot([0, 1], [0, 1], "r-", lw=1.5)
        ax.plot(ALPHAS, covers[p].mean(axis=0), "ko", ms=3.5)
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"Credibility level $\alpha$", title=label)
        if j == 0:
            ax.set_ylabel("Coverage probability")

        ax = axes[1, j]
        r = np.sort(d["rank"].to_numpy())
        u, lo, hi = ecdf_null_band(N)
        ax.fill_between(u, lo, hi, color="cyan", alpha=0.25)
        ax.plot([0, 1], [0, 1], "r-")
        ax.step(r, np.arange(1, N + 1) / N, where="post", color="k")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Posterior rank of true value")
        if j == 0:
            ax.set_ylabel("ECDF")

        ax = axes[2, j]
        inside = (d["true"] >= d["q025"]) & (d["true"] <= d["q975"])
        for ok, col in ((True, "cyan"), (False, "red")):
            e = d[inside == ok]
            ax.errorbar(e["true"], e["median"], yerr=[e["median"] - e["q025"], e["q975"] - e["median"]],
                        fmt="o", color="k", ecolor=col, elinewidth=1.2, ms=2.5, alpha=0.9)
        lo_, hi_ = min(d["true"].min(), d["q025"].min()), max(d["true"].max(), d["q975"].max())
        ax.plot([lo_, hi_], [lo_, hi_], "r-")
        ax.set_xscale("log"); ax.set_yscale("log")
        for axis in (ax.xaxis, ax.yaxis):   # plain major labels, no crowded minor labels
            axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
            axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        rv = pearsonr(d["true"], d["median"])[0]
        ax.set_title(f"r = {rv:.2f}, 95% coverage = {100 * inside.mean():.1f}%", fontsize="medium")
        ax.set_xlabel(f"True {label}")
        if j == 0:
            ax.set_ylabel("Posterior median (95% interval)")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(DEFAULT_OUT), help="study output folder (default: %(default)s)")
    ap.add_argument("--burnin", type=float, default=0.1)
    ap.add_argument("--min-ess", type=float, default=200, help="warn about chains with a smaller ESS")
    ap.add_argument("--fig-dir", default=str(HERE), help="where to write the figures (default: this folder)")
    a = ap.parse_args()

    out = pathlib.Path(a.out).resolve()
    for sdir in sorted(p.parent for p in out.glob("*/logs")):
        S = sdir.name
        df, covers = load_scenario(sdir, S, a.burnin)
        if df.empty:
            print(f"{S}: no logs"); continue
        df.to_csv(sdir / f"{S}_summary.csv", index=False)
        n = df["replicate"].nunique()
        print(f"\n{S}: {n} replicates")
        for p, _ in PARAMS:
            d = df[df["parameter"] == p]
            c50 = covers[p][:, np.argmin(abs(ALPHAS - 0.5))].mean()
            c95 = covers[p][:, np.argmin(abs(ALPHAS - 0.95))].mean()
            lo95, hi95 = binom.ppf([0.025, 0.975], n, 0.95) / n
            print(f"  {p:14s} coverage 50% {c50:.2f}  95% {c95:.3f} (expected 0.95, 95% range {lo95:.2f}-{hi95:.2f})"
                  f"  min ESS {d['ess'].min():.0f}")
        low = df[df["ess"] < a.min_ess]
        if len(low):
            print(f"  WARNING: {low['replicate'].nunique()} replicates have an ESS below {a.min_ess:g}: "
                  f"{sorted(int(r) for r in low['replicate'].unique())[:20]}")
        pdf = pathlib.Path(a.fig_dir) / f"{S}_well_calibrated.pdf"
        title = {"adeGammaFixStem": "Gamma lifetimes, stem-conditioned",
                 "adeGammaFixRoot": "Gamma lifetimes, root-conditioned"}.get(S, S)
        plot(df, covers, f"{title} ({n} replicates)", pdf)
        print(f"  figure: {pdf}")


if __name__ == "__main__":
    main()
