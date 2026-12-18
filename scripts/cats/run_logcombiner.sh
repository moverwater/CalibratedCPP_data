#!/usr/bin/env bash
# Combine the felid re-runs (<analysis>-rep1 ... -rep5, from run_felids_euler.sbatch)
# into one trace and one tree log per analysis, discarding burn-in from each chain.
#
# Usage: ./run_logcombiner.sh [RUN_DIR] [BURNIN_PERCENT]
#   RUN_DIR         folder with <analysis>-rep<k>.log/.trees
#                   (default ../../outputs/felids/reruns)
#   BURNIN_PERCENT  burn-in discarded from each chain (default 40, as in the paper)
#
# Output: $OUT_DIR/<analysis>-combined.{log,trees} (default ../../outputs/felids/combined),
# then the ESS of every parameter of every combined trace is checked (>= 200); the
# exit status is 1 if a combination failed or an ESS is below 200. Combinations that
# are already complete are skipped, so re-running after new chains finish is safe.
#
# LogCombiner runs from the same jars as the chains (moddir-linux, see
# run_felids_euler.sbatch), so it needs Java 25 like BEAST. The combining itself is
# done by ../primates/run_logcombiner.sh, which also leaves out any chain that is an
# exact copy of another (same seed).
#
# Environment: MODDIR (default ./moddir-linux), JAVA (default java on PATH),
# OUT_DIR, TIMEOUT (seconds per LogCombiner call, default 1200), ESS_CHECK=0 to skip
# the ESS check.

set -uo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
RUN_DIR="${1:-$REPO/outputs/felids/reruns}"
BURNIN="${2:-40}"
MODDIR="${MODDIR:-$HERE/moddir-linux}"
JAVA="${JAVA:-java}"
export OUT_DIR="${OUT_DIR:-$REPO/outputs/felids/combined}"

if [ ! -d "$RUN_DIR" ]; then
    echo "run folder not found: $RUN_DIR" >&2
    exit 1
fi
RUN_DIR="$(cd "$RUN_DIR" && pwd)"
if ! ls "$MODDIR"/beast-fx-*.jar >/dev/null 2>&1; then
    echo "no beast-fx jar in $MODDIR: set MODDIR to the folder of runtime jars" >&2
    exit 1
fi
MODDIR="$(cd "$MODDIR" && pwd)"
JAVA_MAJOR="$("$JAVA" -version 2>&1 | head -1 | sed -E 's/.*version "([0-9]+).*/\1/')"
if ! [ "$JAVA_MAJOR" -ge 25 ] 2>/dev/null; then
    echo "the jars need Java 25 or later; '$JAVA' is $("$JAVA" -version 2>&1 | head -1)" >&2
    exit 1
fi

# A logcombiner command for ../primates/run_logcombiner.sh to call.
TMP="$(mktemp -d "${TMPDIR:-/tmp}/felid-logcombiner.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
cat > "$TMP/logcombiner" <<EOF
#!/bin/sh
exec "$JAVA" -Djava.awt.headless=true --module-path "$MODDIR" --add-modules ALL-MODULE-PATH \\
    -m beast.fx/beastfx.app.tools.LogCombiner "\$@"
EOF
chmod +x "$TMP/logcombiner"

echo "combining chains in $RUN_DIR (burn-in $BURNIN% each) into $OUT_DIR"
LOGCOMBINER="$TMP/logcombiner" "$HERE/../primates/run_logcombiner.sh" "$RUN_DIR" "$BURNIN"
