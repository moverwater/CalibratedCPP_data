#!/usr/bin/env bash
#SBATCH --job-name=adeGammaWCS
#SBATCH --array=0-399
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2048
#SBATCH --time=4:00:00
#SBATCH --output=slurm-%x-%A_%a.out
#
# Age-dependent-extinction (Gamma lifetime) well-calibrated study on Euler: array task k runs chain k of the list
# in lib.sh (scenarios sorted by name, replicates by Sample; 2 scenarios x 200 replicates = tasks 0-399), i.e.
# xmls/<scenario>.xml on TREE_i of the simulated trees, started at the true values, with seed SEED_BASE + k, the
# same chain and seed as 2-runBEAST.sh. A 10^6-step chain takes about 35 minutes on an Apple M-series core.
#
# Submit from this folder, with the simulations unpacked (../../../reproduce.sh unpack). Container (recommended):
# set SIF to the Apptainer image of this repository's Docker image (../../../README.md, "Apptainer"). The script then
# runs itself inside it, with the image's Java, BEAST, CalibratedCPP and feast:
#     SIF=/path/to/calibratedcpp-repro.sif sbatch run_euler.sbatch
# Without SIF it needs Java 25, the runtime jars in MODDIR and the feast jar in lib/ (or FEAST_JAR set; see lib.sh).
# Try one chain first:  SIF=... sbatch --array=0 run_euler.sbatch
# APPTAINER is the apptainer executable (default: apptainer, else singularity).
# RESUME=1 continues a chain from its state file (e.g. after a time-out).
#
# Output: <OUT>/<scenario>/logs/<scenario>-<i>.{log,state,run.txt}

set -euo pipefail
HERE="${SLURM_SUBMIT_DIR:-$PWD}"
[[ -f "$HERE/lib.sh" ]] || { echo "submit from the study folder (no lib.sh in $HERE)" >&2; exit 1; }

# --- run inside the container: Slurm runs a copy of this script from its spool folder, so the container runs the
# one in the submit dir. The repository is bound, and OUT if it is set (it may be elsewhere).
if [[ -n "${SIF:-}" && -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]]; then
    APPTAINER="${APPTAINER:-$(command -v apptainer || command -v singularity || echo apptainer)}"
    BINDS="$(cd "$HERE/../../.." && pwd)"
    [[ -n "${OUT:-}" ]] && { OUT="$(cd "$OUT" && pwd)"; export OUT; BINDS="$BINDS,$OUT"; }
    export CONTAINER_IMAGE="$SIF"
    exec "$APPTAINER" exec --bind "$BINDS" "$SIF" bash "$HERE/run_euler.sbatch" "$@"
fi

source "$HERE/lib.sh"
TASK="${SLURM_ARRAY_TASK_ID:?run this as a Slurm array job (sbatch)}"
check_runtime

read -r K S I R0 SHAPE SCALE < <(list_chains | awk -v k="$TASK" '$1 == k') || true
[[ -n "${S:-}" ]] || { echo "task $TASK is past the last chain ($(list_chains | wc -l | tr -d ' ') chains)" >&2; exit 1; }

FLAGS=(-overwrite)
if [[ "${RESUME:-0}" == 1 ]]; then
    [[ -f "$OUT/$S/logs/$S-$I.state" ]] || { echo "RESUME=1 but $OUT/$S/logs/$S-$I.state is missing" >&2; exit 1; }
    FLAGS=(-resume)
fi
mkdir -p "$OUT/$S/logs"
RUN="$OUT/$S/logs/$S-$I.run.txt"
{
    echo "chain      $K: $S replicate $I, xml $HERE/xmls/$S.xml"
    echo "seed       $((SEED_BASE + K))"
    echo "slurm      job ${SLURM_ARRAY_JOB_ID:-?} task $TASK on $(hostname)"
    echo "container  ${CONTAINER_IMAGE:-none}"
    echo "java       $("$JAVA" -version 2>&1 | head -1)"
    echo "calibratedcpp_commit $(cat "$MODDIR/CALIBRATEDCPP_COMMIT" 2>/dev/null || echo unknown)"
    echo "feast      $FEAST_JAR"
    echo "started    $(date '+%Y-%m-%dT%H:%M:%S%z')"
} >> "$RUN"

set +e
run_chain "$K" "$S" "$I" "$R0" "$SHAPE" "$SCALE" "${FLAGS[@]}"
status=$?
set -e
echo "finished   $(date '+%Y-%m-%dT%H:%M:%S%z') (exit $status)" >> "$RUN"
exit $status
