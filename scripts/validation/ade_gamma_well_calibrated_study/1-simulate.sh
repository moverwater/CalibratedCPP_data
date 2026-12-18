#!/bin/bash
#
# Simulate the replicates of the age-dependent-extinction (Gamma lifetime) well-calibrated study.
#
# For each scenario (one LPhy model in lphyScripts/), SLPhy draws R0, shape and scale from their priors,
# the calibrated ages from the ConditionedMRCAPrior, and a calibrated tree, all in ONE run, so row i of the
# true-values log, TREE_i and the calibration log of replicate i belong together by construction.
#
# Writes, per scenario, to outputs/validation/ade_gamma_well_calibrated_study/<scenario>/sim/:
#   <scenario>.lphy                          the model that was run (copied from lphyScripts/)
#   <scenario>.log                           true parameter values, one row per replicate (Sample = 0..N-1)
#   <scenario>_tree.trees                    one tree per replicate (TREE_i), [&stemAge=...] when stem-conditioned
#   <scenario>_r<i>_calibrations_calibrations.log   the calibrated ages of replicate i
# Existing sim/ and logs/ folders are moved to sim.bak-<timestamp> and logs.bak-<timestamp> first. check_sim.py then checks that in every tree
# each calibrated clade is monophyletic with the calibrated age, and the stem is older than the root.
#
#   ./1-simulate.sh                          # 200 replicates of every scenario
#   ./1-simulate.sh 200 adeGammaFixStem      # one scenario
#
# Never pass SLPhy a seed for a multi-replicate run: it re-seeds per replicate and duplicates them.
# In the container (../../../README.md) it uses the image's slphy command. Elsewhere it needs Maven and a
# JDK 25; the CalibratedCPP source is CalibratedCPP/ at the top of this repository (commit in
# ../CALIBRATEDCPP_COMMIT), or CALIBRATEDCPP_REPO.

set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
NREPS="${1:-200}"; shift || true
if ! command -v slphy >/dev/null 2>&1; then
    REPO="${CALIBRATEDCPP_REPO:-$HERE/../../../CalibratedCPP}"
    [[ -f "$REPO/pom.xml" ]] || { echo "CalibratedCPP source not found at $REPO (set CALIBRATEDCPP_REPO)" >&2; exit 1; }
    REPO="$(cd "$REPO" && pwd)"
fi
run_slphy() {   # run_slphy NREPS MODEL: SLPhy writes next to the model
    if command -v slphy >/dev/null 2>&1; then slphy -r "$1" "$2"
    else mvn -q -f "$REPO/pom.xml" -pl calibratedcpp-lphy exec:java \
        -Dexec.mainClass=lphy.core.simulator.SLPhy -Dexec.args="-r $1 $2"; fi
}
OUT="${OUT:-$HERE/../../../outputs/validation/ade_gamma_well_calibrated_study}"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"

if command -v /usr/libexec/java_home >/dev/null 2>&1; then
    JH="$(/usr/libexec/java_home -v 25 2>/dev/null || true)"; [[ -n "$JH" ]] && export JAVA_HOME="$JH"
fi

if [[ $# -gt 0 ]]; then SCENARIOS=("$@"); else
    SCENARIOS=(); for f in "$HERE"/lphyScripts/*.lphy; do SCENARIOS+=("$(basename "${f%.lphy}")"); done
fi

for S in "${SCENARIOS[@]}"; do
    SRC="$HERE/lphyScripts/$S.lphy"
    [[ -f "$SRC" ]] || { echo "ERROR: no model $SRC" >&2; exit 1; }
    SIM="$OUT/$S/sim"
    # the chains of the old trees go with them: 2-runBEAST.sh would take them for chains of the new ones
    STAMP="$(date +%Y%m%d_%H%M%S)"
    for d in "$SIM" "$OUT/$S/logs"; do if [[ -d "$d" ]]; then mv "$d" "$d.bak-$STAMP"; fi; done
    mkdir -p "$SIM"
    cp "$SRC" "$SIM/"

    echo ">> $S: simulating $NREPS replicates"
    run_slphy "$NREPS" "$SIM/$S.lphy" 2>&1 | { grep -E '^Sampled|ERROR|Exception' || true; } | tail -3

    TREES="$SIM/${S}_tree.trees"; LOG="$SIM/$S.log"
    [[ -f "$TREES" && -f "$LOG" ]] || { echo "ERROR: SLPhy wrote no output for $S" >&2; exit 1; }
    # BEAST's newick parser does not accept the "[&R] " rooted marker SLPhy writes
    sed 's/\[&R\] //' "$TREES" > "$TREES.tmp" && mv "$TREES.tmp" "$TREES"

    # consistency: N rows, N trees, N calibration logs, N distinct replicates
    nlog=$(( $(wc -l < "$LOG") - 1 ))
    ntree=$(grep -cE 'tree TREE_[0-9]+=' "$TREES")
    ncal=$(ls "$SIM"/${S}_r*_calibrations_calibrations.log | wc -l | tr -d ' ')
    ndist=$(tail -n +2 "$LOG" | cut -f2- | sort -u | wc -l | tr -d ' ')
    echo "   log rows $nlog, trees $ntree, calibration logs $ncal, distinct parameter rows $ndist (expected $NREPS)"
    if [[ "$nlog" -ne "$NREPS" || "$ntree" -ne "$NREPS" || "$ncal" -ne "$NREPS" || "$ndist" -ne "$NREPS" ]]; then
        echo "ERROR: $S does not have $NREPS distinct replicates; do not use it." >&2; exit 1
    fi
    # every calibrated clade monophyletic with its calibrated age, stem above the root
    python3 "$HERE/check_sim.py" "$SIM" "$S" || { echo "ERROR: $S has trees that do not match their calibrations." >&2; exit 1; }
done
echo "Next: ./2-runBEAST.sh (or sbatch run_euler.sbatch)"
