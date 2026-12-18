#!/usr/bin/env python3
"""Check the simulated replicates of one scenario (called by 1-simulate.sh).

For every replicate i: every calibrated clade in <scenario>_r<i>_calibrations_calibrations.log is monophyletic in
TREE_i of <scenario>_tree.trees, its MRCA age equals the calibrated age, and, without a calibration on all taxa,
the [&stemAge=...] annotation is older than the root.

    python3 check_sim.py <sim folder> <scenario>
"""
import os
import re
import sys


def parse_newick(s):
    """Return (root height, {frozenset of tip labels: clade height}) of a labelled newick tree with branch lengths."""
    s = re.sub(r"\[[^\]]*\]", "", s).strip().rstrip(";")
    pos, clades = 0, {}

    def node():  # returns (height, tips)
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            kids.append(node())
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1  # ")"
        m = re.compile(r"[^:,();]*").match(s, pos)
        label, pos = m.group(0), m.end()
        length = 0.0
        if pos < len(s) and s[pos] == ":":
            m = re.compile(r"[-+0-9.eE]+").match(s, pos + 1)
            length, pos = float(m.group(0)), m.end()
        if not kids:
            return 0.0, frozenset([label]), length
        h = max(kh + kl for kh, _, kl in kids)
        tips = frozenset().union(*(kt for _, kt, _ in kids))
        clades[tips] = h
        return h, tips, length

    h, tips, _ = node()
    return h, tips, clades


def main(sim, S, tol=1e-8):
    with open(os.path.join(sim, f"{S}_tree.trees")) as f:
        trees = {int(m.group(1)): m.group(2) for m in (re.match(r"\s*tree\s+TREE_(\d+)\s*=\s*(.*)$", l) for l in f) if m}
    bad = 0
    for i, body in sorted(trees.items()):
        root_h, tips, clades = parse_newick(body)
        problems, root_cal = [], False
        with open(os.path.join(sim, f"{S}_r{i}_calibrations_calibrations.log")) as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()][1:]
        for taxa, age in rows:
            key, age = frozenset(taxa.split(",")), float(age)
            root_cal |= key == tips
            if key not in clades:
                problems.append(f"clade {sorted(key)[:3]}... not monophyletic")
            elif abs(clades[key] - age) > tol * max(1.0, age):
                problems.append(f"clade {sorted(key)[:3]}... MRCA age {clades[key]} != calibrated age {age}")
        if not root_cal:
            stem = re.search(r"\[&stemAge=([-+0-9.eE]+)\]", body)
            if stem is None or float(stem.group(1)) <= root_h:
                problems.append(f"stem age {stem and stem.group(1)} not above root age {root_h}")
        if problems:
            bad += 1
            print(f"   replicate {i}: " + "; ".join(problems), file=sys.stderr)
    print(f"   {len(trees) - bad} of {len(trees)} trees match their calibrations")
    return bad == 0


if __name__ == "__main__":
    sys.exit(0 if main(*sys.argv[1:3]) else 1)
