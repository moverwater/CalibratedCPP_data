#!/bin/bash
#
# Push scripts/ (run scripts, XMLs, analysis scripts) and the felid jars in
# scripts/cats/moddir-linux/ to the cluster.
#
# Usage (from anywhere):
#   scripts/sync_to_remote.sh user@host:/path/to/dest/        # do the transfer
#   scripts/sync_to_remote.sh -n user@host:/path/to/dest/     # dry run (preview only)
# The destination is the remote copy of the manuscript folder: it gets dest/scripts/.
# Then, on the cluster:  cd dest/scripts/cats && sbatch run_felids_euler.sbatch
#
# Build the jars first with scripts/cats/build_moddir_linux.sh.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

DRY_RUN=""
if [[ "${1:-}" == "-n" ]]; then
    DRY_RUN="-n"
    shift
fi

DEST="${1:-}"
if [[ -z "$DEST" ]]; then
    echo "Usage: $0 [-n] user@host:/path/to/dest/" >&2
    exit 1
fi
DEST="${DEST%/}/"

MOD=scripts/cats/moddir-linux
if ! ls "$MOD"/calibratedcpp-beast-*.jar >/dev/null 2>&1; then
    echo "No jars in $MOD: run scripts/cats/build_moddir_linux.sh first" >&2
    exit 1
fi
echo ">> jars built from CalibratedCPP $(cat "$MOD/CALIBRATEDCPP_COMMIT" 2>/dev/null || echo '(unknown commit)')"

# scripts/: additive push, never --delete, so Slurm logs and anything else written
# on the remote stay. Local plots, data and MCMC output aren't sent.
rsync -avz $DRY_RUN --prune-empty-dirs \
    --exclude='.DS_Store' \
    --exclude='__pycache__/' \
    --exclude='moddir-linux/' \
    --exclude='figures/' \
    --exclude='data/' \
    --exclude='*.pdf' \
    --exclude='*.log' \
    --exclude='*.trees' \
    --exclude='*.state' \
    --exclude='slurm-*.out' \
    ./scripts "$DEST"

# moddir-linux/: exact mirror (--delete), so no stale jar is left behind on the remote.
# Two jars with the same module name stop java with a "two versions of module" error.
rsync -avz $DRY_RUN --delete \
    "./$MOD/" "${DEST}scripts/cats/moddir-linux/"

if [[ -n "$DRY_RUN" ]]; then
    echo ">> DRY RUN: nothing was copied. Run again without -n to transfer."
fi
