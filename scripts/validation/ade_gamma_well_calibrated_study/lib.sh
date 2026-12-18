# Shared by 2-runBEAST.sh and run_euler.sbatch; source it, don't run it. Needs HERE (this folder) set.
#
# One chain per replicate: the scenario's XML (xmls/<scenario>.xml) with the replicate's tree index and true values
# passed with -D. The chains are numbered in a fixed order, scenarios sorted by name and replicates by Sample, and
# chain k gets seed SEED_BASE + k, so a chain has the same seed locally and on the cluster.
#
# Environment (all optional; in the container MODDIR, FEAST_JAR and java come from the image):
#   OUT        study output folder (default: outputs/validation/ade_gamma_well_calibrated_study)
#   MODDIR     folder of runtime jars (default: ../../cats/moddir-linux, from ../../cats/build_moddir_linux.sh)
#   FEAST_JAR  feast jar, for TreeFromNexusFile (default: lib/feast-*.jar here, else feast 11.0.1 in ~/.m2). Get it with
#                mvn dependency:copy -Dartifact=io.github.tgvaughan:feast:11.0.1 -DoutputDirectory=lib
#   JAVA       java 25 or later (default: java_home -v 25 on macOS, else java on PATH)
#   SEED_BASE  seed of chain 0 (default 20261216)
#   CHAIN_LENGTH, LOG_EVERY  override the XML defaults (10^6 and 10^3)

OUT="${OUT:-$HERE/../../../outputs/validation/ade_gamma_well_calibrated_study}"
MODDIR="${MODDIR:-$HERE/../../cats/moddir-linux}"
SEED_BASE="${SEED_BASE:-20261216}"
if [[ -z "${FEAST_JAR:-}" ]]; then
    FEAST_JAR="$(ls "$HERE"/lib/feast-*.jar 2>/dev/null | head -1 || true)"
    [[ -n "$FEAST_JAR" ]] || FEAST_JAR="$HOME/.m2/repository/io/github/tgvaughan/feast/11.0.1/feast-11.0.1.jar"
fi
if [[ -z "${JAVA:-}" ]]; then
    JAVA=java
    if command -v /usr/libexec/java_home >/dev/null 2>&1; then
        JH="$(/usr/libexec/java_home -v 25 2>/dev/null || true)"; [[ -n "$JH" ]] && JAVA="$JH/bin/java"
    fi
fi

check_runtime() {
    ls "$MODDIR"/calibratedcpp-beast-*.jar >/dev/null 2>&1 || { echo "no CalibratedCPP jars in $MODDIR (set MODDIR)" >&2; exit 1; }
    [[ -f "$FEAST_JAR" ]] || { echo "feast jar not found ($FEAST_JAR): set FEAST_JAR, or in this folder run" \
        "mvn dependency:copy -Dartifact=io.github.tgvaughan:feast:11.0.1 -DoutputDirectory=lib" >&2; exit 1; }
    [[ -d "$OUT" ]] || { echo "no study output folder $OUT (run 1-simulate.sh)" >&2; exit 1; }
    MODDIR="$(cd "$MODDIR" && pwd)"; OUT="$(cd "$OUT" && pwd)"
}

# list_chains: one line per chain, "k scenario i R0 shape scale", from the true-values logs in $OUT/*/sim/
list_chains() {
    local S k=0
    for S in $(ls "$OUT" | sort); do
        [[ -f "$OUT/$S/sim/$S.log" && -f "$HERE/xmls/$S.xml" ]] || continue
        awk -F'\t' -v S="$S" 'NR == 1 { for (c = 1; c <= NF; c++) col[$c] = c; next }
            { print S, $col["Sample"], $col["R0"], $col["shape"], $col["scale"] }' "$OUT/$S/sim/$S.log" | sort -k2,2n
    done | while read -r line; do echo "$k $line"; k=$((k + 1)); done
}

# run_chain k S i R0 shape scale [BEAST flags...]: run one chain in $OUT/<S>/logs (log <S>-<i>.log, state <S>-<i>.state)
run_chain() {
    local k="$1" S="$2" i="$3" r0="$4" shape="$5" scale="$6"; shift 6
    local defs="trees=$OUT/$S/sim/${S}_tree.trees,tree_number=$i,init_R0=$r0,init_shape=$shape,init_scale=$scale"
    [[ -n "${CHAIN_LENGTH:-}" ]] && defs+=",chain_length=$CHAIN_LENGTH"
    [[ -n "${LOG_EVERY:-}" ]] && defs+=",log_every=$LOG_EVERY"
    mkdir -p "$OUT/$S/logs"
    (cd "$OUT/$S/logs" && "$JAVA" -Xss256m --module-path "$MODDIR:$FEAST_JAR" --add-modules ALL-MODULE-PATH \
        -m beast.base/beast.base.minimal.BeastMain -seed $((SEED_BASE + k)) -threads 1 "$@" \
        -statefile "$S-$i.state" -D "$defs" "$HERE/xmls/$S.xml")
}
