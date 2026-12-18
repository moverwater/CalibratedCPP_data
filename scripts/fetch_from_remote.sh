#!/bin/bash
#
# Fetch the felid re-runs (outputs/felids/reruns/, written by
# scripts/cats/run_felids_euler.sbatch) back from the cluster into the same folder
# here, plus the Slurm logs from scripts/cats/ into outputs/felids/reruns/slurm/.
# Nothing local is deleted, and .state files (only needed to resume) stay on the cluster.
# Safe to run while chains are still going: run it again later to update the files.
#
# Usage (from anywhere):
#   scripts/fetch_from_remote.sh user@host:/path/to/dest/        # download
#   scripts/fetch_from_remote.sh -n user@host:/path/to/dest/     # dry run (preview only)
# The remote path is the one given to sync_to_remote.sh (it contains scripts/ and outputs/).

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

DRY_RUN=""
if [[ "${1:-}" == "-n" ]]; then
    DRY_RUN="-n"
    shift
fi

SRC="${1:-}"
if [[ -z "$SRC" ]]; then
    echo "Usage: $0 [-n] user@host:/path/to/dest/" >&2
    exit 1
fi
SRC="${SRC%/}"
OUT=outputs/felids/reruns

[[ -n "$DRY_RUN" ]] || mkdir -p "$OUT/slurm"
rsync -avz $DRY_RUN \
    --exclude='*.state' \
    --exclude='*.tmp' \
    "$SRC/$OUT/" "$OUT/"
rsync -avz $DRY_RUN \
    --include='slurm-felids-*.out' \
    --exclude='*' \
    "$SRC/scripts/cats/" "$OUT/slurm/"

if [[ -n "$DRY_RUN" ]]; then
    echo ">> DRY RUN: nothing was copied. Run again without -n to download."
    exit 0
fi

# Which chains have finished? Each start (or resume) of a chain appends a "started"
# line to its .run.txt and, when BEAST exits, a "finished ... (exit N)" line.
total=0; ok=0; failed=()
for r in "$OUT"/*.run.txt; do
    [[ -e "$r" ]] || continue
    total=$((total + 1))
    last="$(grep -E '^(started|finished)' "$r" | tail -1 | grep '^finished' || true)"
    if [[ "$last" == *"(exit 0)" ]]; then
        ok=$((ok + 1))
    elif [[ -n "$last" ]]; then
        failed+=("$(basename "$r" .run.txt)")
    fi
done
echo ">> $total chains in $OUT: $ok finished, ${#failed[@]} failed, $((total - ok - ${#failed[@]})) still running (or killed, e.g. by the time limit)"
for f in ${failed[@]+"${failed[@]}"}; do echo "   failed: $f"; done
