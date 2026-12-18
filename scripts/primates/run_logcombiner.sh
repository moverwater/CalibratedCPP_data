#!/usr/bin/env bash
# Combine replicate BEAST runs (-rep1 ... -rep5) into one trace and tree log
# per analysis, using LogCombiner (BEAST 2.8).
#
# Usage: ./run_logcombiner.sh [RUN_DIR] [BURNIN_PERCENT]
#   RUN_DIR         directory holding <name>-rep<N>.log/.trees, absolute or relative to
#                   this script (default ../../outputs/primates/data)
#   BURNIN_PERCENT  burnin discarded from each replicate (default 10)
#
# Output goes to $OUT_DIR/<name>-combined.{log,trees} (default ../../outputs/primates/combined); runs that already have a complete output are skipped, so the script can
# be re-run to resume. Afterwards it checks that every parameter has ESS >= 200
# (check_ess.py) and exits with status 1 if not.
#
# A replicate run with the same seed as another is the same chain. Any replicate
# whose samples all match another replicate's (over the samples both have) is left
# out; the longer copy is kept. Set REPS (e.g. REPS="1 2 3") to skip this check and
# use the same replicates for every analysis.

set -uo pipefail

# logcombiner on the PATH, else the standard macOS install of BEAST 2.8.0.
LOGCOMBINER="${LOGCOMBINER:-$(command -v logcombiner || echo "/Applications/BEAST 2.8.0/bin/logcombiner")}"
REPS_OVERRIDE="${REPS:-}"
# LogCombiner sometimes writes its output but fails to exit; give up on a job
# once it reports "Wrote ... lines", or after this many seconds.
TIMEOUT="${TIMEOUT:-1200}"

# Sample rows of a BEAST trace: no comments, no column header.
samples() { grep -v '^#' "$1" | tail -n +2; }

# True if two traces agree on every sample they share.
same_chain() {
    local n1 n2 n
    n1=$(samples "$1" | wc -l); n2=$(samples "$2" | wc -l)
    n=$(( n1 < n2 ? n1 : n2 ))
    [ "$n" -gt 0 ] && cmp -s <(samples "$1" | head -n "$n") <(samples "$2" | head -n "$n")
}

# Replicate numbers to combine for one analysis, in ascending order. Replicates are
# visited longest first, so a duplicate is always the shorter copy.
reps_for() {
    if [ -n "$REPS_OVERRIDE" ]; then echo "$REPS_OVERRIDE"; return; fi
    local name=$1 kept=() f r n k dup
    while read -r n r; do
        dup=""
        for k in "${kept[@]+"${kept[@]}"}"; do
            if same_chain "$name-rep$r.log" "$name-rep$k.log"; then dup=$k; break; fi
        done
        if [ -n "$dup" ]; then
            echo "  $name: leaving out rep$r, identical to rep$dup" >&2
        else
            kept+=("$r")
        fi
    done < <(for f in "$name"-rep*.log; do
                 r=${f##*-rep}; r=${r%.log}
                 echo "$(samples "$f" | wc -l) $r"
             done | sort -k1,1nr -k2,2n)
    printf '%s\n' "${kept[@]}" | sort -n | tr '\n' ' ' | sed 's/ $//'
}

cd "$(dirname "$0")"
SCRIPT_DIR="$PWD"
RUN_DIR="${1:-../../outputs/primates/data}"
BURNIN="${2:-10}"
mkdir -p "${OUT_DIR:-../../outputs/primates/combined}"
OUT_DIR="$(cd "${OUT_DIR:-../../outputs/primates/combined}" && pwd)"

if [ ! -x "$LOGCOMBINER" ]; then
    echo "logcombiner not found at $LOGCOMBINER (override with \$LOGCOMBINER)" >&2
    exit 1
fi
if [ ! -d "$RUN_DIR" ]; then
    echo "run directory not found: $RUN_DIR" >&2
    exit 1
fi

cd "$RUN_DIR"
status=0

for rep1 in *-rep1.log; do
    [ -e "$rep1" ] || { echo "no *-rep1.log files in $RUN_DIR" >&2; exit 1; }
    name="${rep1%-rep1.log}"
    reps="$(reps_for "$name")" || { status=1; continue; }

    for ext in log trees; do
        out="$OUT_DIR/$name-combined.$ext"
        err="$OUT_DIR/$name-$ext.stderr"

        inputs=()
        missing=""
        for r in $reps; do
            f="$name-rep$r.$ext"
            [ -f "$f" ] && inputs+=(-log "$f") || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "SKIP $name.$ext (missing:$missing)" >&2
            status=1
            continue
        fi

        if [ -s "$out" ] && grep -q '^Wrote' "$err" 2>/dev/null; then
            echo "skip $out (already complete)"
            continue
        fi

        echo "combining $name.$ext (reps $reps) -> $out"
        "$LOGCOMBINER" -b "$BURNIN" "${inputs[@]}" -o "$out" >/dev/null 2>"$err" &
        pid=$!
        waited=0
        while [ "$waited" -lt "$TIMEOUT" ]; do
            grep -q '^Wrote' "$err" 2>/dev/null && break
            kill -0 "$pid" 2>/dev/null || break
            sleep 2
            waited=$((waited + 2))
        done
        sleep 2
        pkill -P "$pid" 2>/dev/null
        kill "$pid" 2>/dev/null
        wait "$pid" 2>/dev/null

        if grep -q '^Wrote' "$err" 2>/dev/null; then
            grep '^Wrote' "$err"
        else
            echo "FAILED $name.$ext (see $err)" >&2
            status=1
        fi
    done
done

# Every parameter of every combined trace should have ESS >= 200.
# ESS_CHECK=0 skips this (reproduce.sh runs the check itself).
if [ "${ESS_CHECK:-1}" != 0 ]; then
    echo "ESS check:"
    "${PYTHON:-python3}" -B "$SCRIPT_DIR/check_ess.py" "$OUT_DIR" || status=1
fi

exit $status
