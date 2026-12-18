#!/usr/bin/env bash
# Build CalibratedCPP inside the image (Dockerfile, stage `build`) and lay out what the scripts
# run, so that nothing needs Maven or the network at run time:
#
#   $DEST/moddir/         BEAST runtime jars (BEAST, CalibratedCPP, dependencies, JavaFX for this
#                         platform), built by scripts/cats/build_moddir_linux.sh: the felid,
#                         primate and validation XMLs run from these
#   $DEST/ccd/            the CCD package, for TreeAnnotator's CCD0 topology
#   $DEST/beast-extra/    further BEAST packages the XMLs use (feast)
#   $DEST/lphybeast/      module path of LPhyBEAST with the CalibratedCPP extension (`convert`)
#   $DEST/lphy/           class path of LPhy with CalibratedCPP (SLPhy, and the LPhy test classes)
#   $DEST/beast-test/     class path of the BEAST module's tests and benchmarks (JUnit, JMH)
#   $DEST/junit/          JUnit console launcher
#   $DEST/CALIBRATEDCPP_COMMIT
#
# Usage: build_calibratedcpp.sh SRC DEST

set -euo pipefail
SRC="$1"
DEST="$2"
CCD_VERSION="${CCD_VERSION:-1.2.0}"
FEAST_VERSION="${FEAST_VERSION:-11.0.1}"
JUNIT_CONSOLE_VERSION="${JUNIT_CONSOLE_VERSION:-1.10.2}"
MVN=(mvn -B -q -f "$SRC/pom.xml")

case "$(uname -m)" in
    x86_64)        PLATFORM=linux ;;
    aarch64|arm64) PLATFORM=linux-aarch64 ;;
    *) echo "unsupported architecture $(uname -m)" >&2; exit 1 ;;
esac

# The commit: from the git checkout if there is one, else from the CALIBRATEDCPP_COMMIT file a
# source archive carries.
if [[ -d "$SRC/.git" ]]; then
    git config --global --add safe.directory "$SRC"
    git -C "$SRC" rev-parse HEAD > "$SRC/CALIBRATEDCPP_COMMIT"
    rm -rf "$SRC/.git"
fi
COMMIT="$(cat "$SRC/CALIBRATEDCPP_COMMIT" 2>/dev/null || echo unknown)"
echo ">> CalibratedCPP $COMMIT, JavaFX platform $PLATFORM"
mkdir -p "$DEST"
echo "$COMMIT" > "$DEST/CALIBRATEDCPP_COMMIT"

# Install every module (the launcher and the tests resolve their siblings from ~/.m2)
"${MVN[@]}" install -DskipTests -Djavafx.platform="$PLATFORM"
"${MVN[@]}" -pl calibratedcpp-beast,calibratedcpp-lphy test-compile -Djavafx.platform="$PLATFORM"

# Only the platform-classified JavaFX jars carry classes; the unclassified ones are empty and
# would be duplicate modules on a module path.
drop_generic_javafx() {
    find "$1" -maxdepth 1 -type f \( -name 'javafx-*.jar' -o -name 'jdk-jsobject-*.jar' \) \
        ! -name "*-$PLATFORM.jar" -delete
}
copy_deps() {   # module scope dir [extra maven args]
    local module="$1" scope="$2" dir="$3"; shift 3
    mkdir -p "$dir"
    "${MVN[@]}" -pl "$module" dependency:copy-dependencies -DincludeScope="$scope" \
        -Djavafx.platform="$PLATFORM" -DoutputDirectory="$dir" "$@"
    drop_generic_javafx "$dir"
}

# BEAST runtime: the same script that built the jars of the felid chains
MODDIR_OUT="$DEST/moddir" CALIBRATEDCPP_REPO="$SRC" JAVAFX_PLATFORM="$PLATFORM" \
    bash /tmp/build_moddir_linux.sh

# CCD, for TreeAnnotator -topology CCD0 (BEAST 2.8 package, on Maven Central)
mkdir -p "$DEST/ccd"
"${MVN[@]}" -pl calibratedcpp-beast dependency:copy -Dartifact="io.github.compevol:ccd:$CCD_VERSION" \
    -DoutputDirectory="$DEST/ccd"

# LPhyBEAST (convert): the launcher's core dependencies, without the optional extension profiles
copy_deps calibratedcpp-lphybeast-launcher runtime "$DEST/lphybeast" -P-all
rm -f "$DEST"/lphybeast/jmh-*.jar

# feast, for TreeFromNexusFile in the XMLs of the well-calibrated study; the beast wrapper adds it
# to the module path, and the study's scripts find it through FEAST_JAR (Dockerfile)
mkdir -p "$DEST/beast-extra"
"${MVN[@]}" -pl calibratedcpp-beast dependency:copy -Dartifact="io.github.tgvaughan:feast:$FEAST_VERSION" \
    -DoutputDirectory="$DEST/beast-extra"

# LPhy: the calibratedcpp-lphy jar, its dependencies and its test classes
copy_deps calibratedcpp-lphy test "$DEST/lphy/lib"
cp "$SRC"/calibratedcpp-lphy/target/calibratedcpp-lphy-*.jar "$DEST/lphy/lib/"
rm -f "$DEST"/lphy/lib/*-sources.jar "$DEST"/lphy/lib/*-javadoc.jar "$DEST"/lphy/lib/*-tests.jar
cp -r "$SRC/calibratedcpp-lphy/target/test-classes" "$DEST/lphy/test-classes"

# BEAST module tests and benchmarks: classes, test classes (with the JMH benchmark list) and deps
copy_deps calibratedcpp-beast test "$DEST/beast-test/lib"
cp -r "$SRC/calibratedcpp-beast/target/classes" "$DEST/beast-test/classes"
cp -r "$SRC/calibratedcpp-beast/target/test-classes" "$DEST/beast-test/test-classes"

# JUnit console launcher, to run single test methods without Maven
mkdir -p "$DEST/junit"
"${MVN[@]}" -pl calibratedcpp-beast dependency:copy \
    -Dartifact="org.junit.platform:junit-platform-console-standalone:$JUNIT_CONSOLE_VERSION" \
    -DoutputDirectory="$DEST/junit"

# The source itself, for reference (the test resources hold the example XMLs)
mkdir -p "$DEST/src"
(cd "$SRC" && tar -c --exclude='./*/target' --exclude=./target .) | tar -x -C "$DEST/src"

chmod -R a+rX "$DEST"
echo ">> Done: $(du -sh "$DEST" | cut -f1) in $DEST"
