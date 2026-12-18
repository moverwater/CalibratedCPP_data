#!/bin/bash
#
# Build scripts/cats/moddir-linux/: the runtime jars (BEAST, CalibratedCPP and their
# dependencies, with Linux JavaFX) that run_felids_euler.sbatch puts on the Java module path.
#
# The CalibratedCPP source is read from CALIBRATEDCPP_REPO (default: CalibratedCPP/ at the
# top of this repository). If that is a git repository, the jars are built from a commit
# (CALIBRATEDCPP_REF, default main), exported with `git archive`, so uncommitted edits and
# the current branch don't leak into the build. If it is a plain source folder (e.g. a
# downloaded release), it is built as it is, and its commit is read from its
# CALIBRATEDCPP_COMMIT file if it has one. The commit is written to
# moddir-linux/CALIBRATEDCPP_COMMIT.
#
#   scripts/cats/build_moddir_linux.sh                  # CalibratedCPP/ at the top of this repo
#   CALIBRATEDCPP_REF=v1.0.0 scripts/cats/build_moddir_linux.sh
#   CALIBRATEDCPP_REPO=../CalibratedCPP scripts/cats/build_moddir_linux.sh
#   JAVAFX_PLATFORM=linux-aarch64 scripts/cats/build_moddir_linux.sh   # ARM cluster
#
# run_felids_euler.sbatch looks for moddir-linux/ beside itself; on a cluster, copy the
# folder there together with the scripts.
#
# Needs Maven and a JDK 25 (on macOS, found with java_home).

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MOD="${MODDIR_OUT:-$HERE/moddir-linux}"   # MODDIR_OUT: build elsewhere (the Docker image does)
REPO="${CALIBRATEDCPP_REPO:-$HERE/../../CalibratedCPP}"
REF="${CALIBRATEDCPP_REF:-main}"

if [[ ! -f "$REPO/pom.xml" && ! -d "$REPO/.git" ]]; then
    echo "ERROR: CalibratedCPP source not found at $REPO (set CALIBRATEDCPP_REPO)" >&2
    exit 1
fi
REPO="$(cd "$REPO" && pwd)"
if [[ -d "$REPO/.git" ]]; then
    COMMIT="$(git -C "$REPO" rev-parse --verify "$REF^{commit}")"
    REF_LABEL="$REF"
else
    COMMIT="$(cat "$REPO/CALIBRATEDCPP_COMMIT" 2>/dev/null || echo unknown)"
    REF_LABEL="source folder $REPO"
fi

if command -v /usr/libexec/java_home >/dev/null 2>&1; then
    JH="$(/usr/libexec/java_home -v 25 2>/dev/null || true)"
    [[ -n "$JH" ]] && export JAVA_HOME="$JH"
fi
JAVA_BIN="${JAVA_HOME:+$JAVA_HOME/bin/}java"

if [[ -n "${JAVAFX_PLATFORM:-}" ]]; then
    PLATFORM="$JAVAFX_PLATFORM"
elif [[ "$(uname -s)" == "Linux" ]]; then
    case "$(uname -m)" in
        x86_64)        PLATFORM="linux" ;;
        aarch64|arm64) PLATFORM="linux-aarch64" ;;
        *) echo "ERROR: unsupported Linux arch $(uname -m); set JAVAFX_PLATFORM" >&2; exit 1 ;;
    esac
else
    PLATFORM="linux"    # building on macOS for an x86_64 Linux cluster such as Euler
fi
echo ">> CalibratedCPP $REF_LABEL = $COMMIT"
echo ">> JAVA_HOME=${JAVA_HOME:-<default>}, JavaFX platform $PLATFORM"

SRC="$(mktemp -d "${TMPDIR:-/tmp}/calibratedcpp-src.XXXXXX")"
trap 'rm -rf "$SRC"' EXIT
if [[ -d "$REPO/.git" ]]; then
    git -C "$REPO" archive "$COMMIT" | tar -x -C "$SRC"
else
    (cd "$REPO" && tar -c --exclude=./target --exclude='./*/target' .) | tar -x -C "$SRC"
fi

echo ">> Packaging calibratedcpp-beast ..."
mvn -q -f "$SRC/pom.xml" -pl calibratedcpp-beast -am package -DskipTests

echo ">> Copying runtime dependencies ..."
rm -rf "$MOD"
mvn -q -f "$SRC/pom.xml" -pl calibratedcpp-beast dependency:copy-dependencies \
    -DincludeScope=runtime -Djavafx.platform="$PLATFORM" -DoutputDirectory="$MOD"
# The module's own jar; -sources/-tests/-javadoc jars would be duplicate modules.
find "$SRC/calibratedcpp-beast/target" -maxdepth 1 -name 'calibratedcpp-beast-*.jar' \
    ! -name '*-sources.jar' ! -name '*-tests.jar' ! -name '*-javadoc.jar' \
    -exec cp {} "$MOD"/ \;
rm -f "$MOD"/jmh-core-*.jar
# Only the platform-classified JavaFX jars carry classes; the generic ones are empty
# placeholders that clash as duplicate modules under --add-modules ALL-MODULE-PATH.
find "$MOD" -maxdepth 1 -type f \( -name 'javafx-*.jar' -o -name 'jdk-jsobject-*.jar' \) \
    ! -name "*-$PLATFORM.jar" -delete
echo "$COMMIT" > "$MOD/CALIBRATEDCPP_COMMIT"

ls "$MOD"/calibratedcpp-beast-*.jar "$MOD"/beast-base-*.jar "$MOD"/javafx-graphics-*-"$PLATFORM".jar >/dev/null
DUPS=$(ls "$MOD"/*.jar | xargs -n1 basename \
    | sed -E 's/-[0-9][^-]*(-[A-Za-z]+[0-9]*)?(-(linux|linux-aarch64))?\.jar$//' | sort | uniq -d)
if [[ -n "$DUPS" ]]; then
    echo "ERROR: several versions of: $DUPS" >&2
    exit 1
fi
"$JAVA_BIN" --module-path "$MOD" --validate-modules >/dev/null
echo ">> Done: $(ls "$MOD"/*.jar | wc -l | tr -d ' ') jars in $MOD (CalibratedCPP $COMMIT)"
