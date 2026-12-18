#!/bin/bash
#
# Run the chains of the age-dependent-extinction (Gamma lifetime) well-calibrated study on this machine, JOBS at a
# time: for every simulated replicate i of every scenario, xmls/<scenario>.xml on TREE_i, started at the true values.
# Logs go to outputs/validation/ade_gamma_well_calibrated_study/<scenario>/logs/<scenario>-<i>.log. A chain whose log
# already reaches the chain length is skipped, so the script can be rerun after a stop. Settings: see lib.sh.
#
#   ./2-runBEAST.sh            # all chains, 8 at a time
#   ./2-runBEAST.sh 4          # 4 at a time
#
# On a Slurm cluster use run_euler.sbatch instead (same chains, same seeds). A 10^6-step chain takes about
# 35 minutes on one Apple M-series core.

set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/lib.sh"
JOBS="${1:-8}"
check_runtime

one() {   # one k S i R0 shape scale
    local S="$2" i="$3" log len
    log="$OUT/$S/logs/$S-$i.log"
    len="${CHAIN_LENGTH:-1000000}"
    if [[ -f "$log" && "$(tail -1 "$log" | cut -f1)" == "$len" ]]; then echo "skip $S-$i (done)"; return 0; fi
    mkdir -p "$OUT/$S/logs"
    if run_chain "$@" -overwrite > "$OUT/$S/logs/$S-$i.out" 2>&1; then echo "done $S-$i"
    else echo "FAILED $S-$i (see $OUT/$S/logs/$S-$i.out)"; fi
}
export -f one run_chain
export HERE OUT MODDIR FEAST_JAR JAVA SEED_BASE CHAIN_LENGTH LOG_EVERY

list_chains | xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _
echo "Next: python3 3-plot.py"
