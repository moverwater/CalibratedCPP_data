#!/usr/bin/env bash
#SBATCH --job-name=felids
#SBATCH --array=0-29
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4096
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%x-%A_%a.out
#
# Felid analyses on Euler: every XML in xmls/ x NREPS independent chains, one chain
# per array task. Each chain gets its own seed (SEED_BASE + task id), written to
# its run record, so no two chains share a seed.
#
# Container (recommended): set SIF to the Apptainer image of this repository's Docker image
# (README.md, "Cluster runs with Apptainer"). The script then runs itself inside it, and BEAST
# runs from the image's jars, the same as in ./reproduce.sh felids:
#     SIF=/path/to/calibratedcpp-repro.sif sbatch run_felids_euler.sbatch
#
# Without SIF, BEAST runs straight from a folder of jars (no BEAST install or package manager):
# the runtime jars of BEAST, CalibratedCPP and their dependencies (with Linux JavaFX), built from CalibratedCPP with Maven. Its commit is read from
# moddir-linux/CALIBRATEDCPP_COMMIT and written to each run record. Put
# moddir-linux/ next to this script on Euler, or point MODDIR at it. It needs Java
# 25 on PATH (or JAVA=...).
#
# Submit from scripts/cats/:
#     sbatch run_felids_euler.sbatch
# The array size must be (number of XMLs) x NREPS. The default of 0-29 covers
# the 6 XMLs in xmls/ x 5 chains. For a subset, put those XMLs in their own folder
# and set XML_DIR and --array to match.
#
# The paper's chains were run as one array over 8 XMLs (two more prior-only
# analyses, not used in the paper and not kept), so their task numbers, and with
# them their seeds, differ from this numbering. To repeat a chain exactly, run it
# with the seed listed for it in felid_seeds.tsv.
# Try one chain first:  MODDIR=... sbatch --array=0 run_felids_euler.sbatch
#
# Environment (all optional except MODDIR when moddir-linux isn't in the submit dir):
#   SIF         Apptainer image to run in (then MODDIR and JAVA come from the image)
#   APPTAINER   apptainer executable (default: apptainer, else singularity)
#   MODDIR      folder of runtime jars (default: $SLURM_SUBMIT_DIR/moddir-linux)
#   JAVA        java executable, version 25 or later (default: java on PATH)
#   JAVA_OPTS   JVM options (default: -Xss256m -Xmx3g; a full-alignment chain peaks
#               at about 0.4 GB resident)
#   XML_DIR     folder of the analysis XMLs (default: $SLURM_SUBMIT_DIR/xmls)
#   OUT_DIR     where the chains write (default: outputs/felids/reruns in the
#               manuscript folder, i.e. ../../outputs/felids/reruns from the submit
#               dir). On /cluster/scratch it is purged after two weeks: copy it off.
#   NREPS       chains per XML (default 5)
#   SEED_BASE   seed of task 0; task i gets SEED_BASE + i (default 20261214)
#   BEAST_ARGS  extra BEAST arguments
#   RESUME=1    continue a chain from its .state file (e.g. after a time-out)
#   OVERWRITE=1 replace a finished chain's output instead of refusing
#
# Output, per chain, in OUT_DIR: <analysis>-rep<k>.{xml,log,trees,xml.state} and
# <analysis>-rep<k>.run.txt (seed, node, times, Java version, jar checksums).
# moddir.sha256 lists the checksum of every jar used. Combine the chains of each
# analysis (40% burn-in from each, as in the paper) with:
#     ./run_logcombiner.sh "$OUT_DIR"

set -euo pipefail

now() { date '+%Y-%m-%dT%H:%M:%S%z'; }

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"

# --- run inside the container -------------------------------------------------
# Slurm runs a copy of this script from its spool folder, so the container runs the one in the
# submit dir. The repository (two levels up) is bound, so the chains write to it as outside.
if [[ -n "${SIF:-}" && -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]]; then
    APPTAINER="${APPTAINER:-$(command -v apptainer || command -v singularity || echo apptainer)}"
    REPO_ROOT="$(cd "$SUBMIT_DIR/../.." && pwd)"
    BINDS="$REPO_ROOT"
    [[ -n "${OUT_DIR:-}" ]] && { mkdir -p "$OUT_DIR"; BINDS="$BINDS,$(cd "$OUT_DIR" && pwd)"; }
    [[ -n "${XML_DIR:-}" ]] && BINDS="$BINDS,$(cd "$XML_DIR" && pwd)"
    export CONTAINER_IMAGE="$SIF"
    exec "$APPTAINER" exec --bind "$BINDS" "$SIF" bash "$SUBMIT_DIR/run_felids_euler.sbatch" "$@"
fi

MODDIR="${MODDIR:-$SUBMIT_DIR/moddir-linux}"
JAVA="${JAVA:-java}"
JAVA_OPTS="${JAVA_OPTS:--Xss256m -Xmx3g}"
XML_DIR="${XML_DIR:-$SUBMIT_DIR/xmls}"
OUT_DIR="${OUT_DIR:-$SUBMIT_DIR/../../outputs/felids/reruns}"
NREPS="${NREPS:-5}"
SEED_BASE="${SEED_BASE:-20261214}"
BEAST_ARGS="${BEAST_ARGS:-}"
TASK="${SLURM_ARRAY_TASK_ID:?run this as a Slurm array job (sbatch)}"

# --- check the runtime --------------------------------------------------------
if ! ls "$MODDIR"/calibratedcpp-beast-*.jar >/dev/null 2>&1 \
   || ! ls "$MODDIR"/beast-base-*.jar >/dev/null 2>&1; then
    echo "no calibratedcpp-beast and beast-base jars in $MODDIR: set MODDIR to the moddir-linux folder" >&2
    exit 1
fi
MODDIR="$(cd "$MODDIR" && pwd)"
command -v "$JAVA" >/dev/null 2>&1 || { echo "java not found ($JAVA): load Java 25 or set JAVA" >&2; exit 1; }
JAVA_VERSION="$("$JAVA" -version 2>&1 | head -1)"
JAVA_MAJOR="$(printf '%s\n' "$JAVA_VERSION" | sed -E 's/.*version "([0-9]+).*/\1/')"
if ! [ "$JAVA_MAJOR" -ge 25 ] 2>/dev/null; then
    echo "the jars need Java 25 or later; $JAVA is: $JAVA_VERSION" >&2
    exit 1
fi

# --- pick this task's chain ---------------------------------------------------
shopt -s nullglob
XMLS=("$XML_DIR"/*.xml)
shopt -u nullglob
NXML=${#XMLS[@]}
if [ "$NXML" -eq 0 ]; then
    echo "no XMLs in $XML_DIR" >&2
    exit 1
fi
if [ "$TASK" -ge $((NXML * NREPS)) ]; then
    echo "task $TASK is past the last chain ($NXML XMLs x $NREPS reps = $((NXML * NREPS)) tasks)" >&2
    exit 1
fi

XML_SRC="${XMLS[$((TASK / NREPS))]}"
REP=$((TASK % NREPS + 1))
SEED=$((SEED_BASE + TASK))
NAME="$(basename "$XML_SRC" .xml)-rep$REP"

mkdir -p "$OUT_DIR"
cd "$OUT_DIR"
OUT_DIR="$(pwd)"

# --- record the jars (once per output folder; same content from every task) ---
MANIFEST="$(cd "$MODDIR" && sha256sum ./*.jar | sed 's| \./| |' | sort -k2)"
if [ ! -f moddir.sha256 ]; then
    tmp="moddir.sha256.$TASK.$$"
    printf '%s\n' "$MANIFEST" > "$tmp" && mv -f "$tmp" moddir.sha256
fi
if [ "$MANIFEST" != "$(cat moddir.sha256)" ]; then
    echo "warning: the jars in $MODDIR differ from those listed in $OUT_DIR/moddir.sha256" >&2
fi

# --- run --------------------------------------------------------------------
# BEAST names its output after the XML ($(filebase)), so each chain runs its own copy.
FLAGS=()
if [ "${RESUME:-0}" = 1 ]; then
    [ -f "$NAME.xml.state" ] || { echo "RESUME=1 but $OUT_DIR/$NAME.xml.state is missing" >&2; exit 1; }
    FLAGS+=(-resume)
elif [ -e "$NAME.log" ]; then
    if [ "${OVERWRITE:-0}" = 1 ]; then
        FLAGS+=(-overwrite)
    else
        echo "$OUT_DIR/$NAME.log exists; set OVERWRITE=1 to replace it or RESUME=1 to continue it" >&2
        exit 1
    fi
fi
[ "${RESUME:-0}" = 1 ] || cp "$XML_SRC" "$NAME.xml"

jar_sum() { printf '%s\n' "$MANIFEST" | grep " $1-[0-9]" | awk '{print $2, $1}' | head -1; }
{
    echo "analysis   $(basename "$XML_SRC")"
    echo "xml_sha256 $(sha256sum "$XML_SRC" | cut -d' ' -f1)"
    echo "replicate  $REP"
    echo "seed       $SEED"
    echo "slurm      job ${SLURM_ARRAY_JOB_ID:-?} task $TASK on $(hostname)"
    echo "cpu        $(grep -m1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2- | sed 's/^ //')"
    echo "container  ${CONTAINER_IMAGE:-none}"
    echo "java       $JAVA_VERSION"
    echo "java_opts  $JAVA_OPTS"
    echo "moddir     $MODDIR (all jars: moddir.sha256, $(printf '%s\n' "$MANIFEST" | sha256sum | cut -c1-16))"
    echo "calibratedcpp_commit $(cat "$MODDIR/CALIBRATEDCPP_COMMIT" 2>/dev/null || echo unknown)"
    echo "jar        $(jar_sum calibratedcpp-beast)"
    echo "jar        $(jar_sum beast-base)"
    echo "jar        $(jar_sum beast-orc)"
    echo "resume     ${RESUME:-0}"
    echo "args       -seed $SEED -threads 1 ${FLAGS[*]:-} $BEAST_ARGS"
    echo "started    $(now)"
} >> "$NAME.run.txt"

echo "task $TASK: $NAME, seed $SEED, in $OUT_DIR"
set +e
# shellcheck disable=SC2086  # JAVA_OPTS and BEAST_ARGS are lists of words
"$JAVA" $JAVA_OPTS --module-path "$MODDIR" --add-modules ALL-MODULE-PATH \
    -m beast.base/beast.base.minimal.BeastMain \
    -seed "$SEED" -threads 1 ${FLAGS[@]+"${FLAGS[@]}"} $BEAST_ARGS "$NAME.xml"
status=$?
set -e

echo "finished   $(now) (exit $status)" >> "$NAME.run.txt"
exit $status
