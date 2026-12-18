#!/usr/bin/env python3
"""Check that every parameter in the combined traces has ESS >= 200.

ESS is computed the way BEAST and Tracer do (beast.base.util.ESS): autocovariance
summed over pairs of lags until a pair sums to zero or less, up to lag 2000. The
combined trace is treated as one chain, as Tracer does with LogCombiner output.

Usage:
    python3 check_ess.py [--min=200] [FILE_OR_DIR ...]   # default: combinedLogs/

Exits with status 1 if any parameter is below the threshold.
"""

import glob
import os
import sys

import numpy as np

MAX_LAG = 2000


def ess(x):
    """Effective sample size of one trace (BEAST's calcESS, step size cancels)."""
    x = np.asarray(x, dtype=float)
    if x.min() == x.max():
        return None   # constant, e.g. a uniform calibration's logP while inside its bounds
    n = len(x)
    d = x - x.mean()
    gamma0 = d @ d / n
    var = gamma0
    prev = gamma0
    for lag in range(1, min(n - 1, MAX_LAG) + 1):
        g = d[:n - lag] @ d[lag:] / (n - lag)
        if lag % 2 == 0:
            if prev + g > 0:
                var += 2 * (prev + g)
            else:
                break
        prev = g
    return n * gamma0 / var


def read_trace(path):
    with open(path) as fh:
        lines = [l for l in fh if l.strip() and not l.startswith("#")]
    # BEAST ends each line with a tab
    header = lines[0].rstrip("\r\n\t").split("\t")
    data = np.array([[float(v) for v in l.rstrip("\r\n\t").split("\t")] for l in lines[1:]])
    return header, data


def main():
    threshold = 200.0
    paths = []
    for a in sys.argv[1:]:
        if a.startswith("--min="):
            threshold = float(a.split("=", 1)[1])
        else:
            paths.append(a)
    base = os.path.dirname(os.path.abspath(__file__))
    paths = paths or [os.path.join(base, "combinedLogs")]

    files = []
    for p in paths:
        files += sorted(glob.glob(os.path.join(p, "*-combined.log"))) if os.path.isdir(p) else [p]
    if not files:
        sys.exit("no *-combined.log files found in %s" % ", ".join(paths))

    failed = False
    for path in files:
        header, data = read_trace(path)
        values = {h: ess(data[:, i]) for i, h in enumerate(header) if h != "Sample"}
        values = {h: v for h, v in values.items() if v is not None}
        low = sorted((v, h) for h, v in values.items() if v < threshold)
        worst_v, worst_h = min((v, h) for h, v in values.items())
        name = os.path.basename(path)
        if low:
            failed = True
            print("FAIL %s: %d of %d parameters below ESS %g" % (name, len(low), len(values), threshold))
            for v, h in low:
                print("       %-40s %7.1f" % (h, v))
        else:
            print("ok   %s: min ESS %.1f (%s), %d samples" % (name, worst_v, worst_h, len(data)))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
