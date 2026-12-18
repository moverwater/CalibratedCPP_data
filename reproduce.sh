#!/usr/bin/env bash
# Reproduce the results of "Unbiased Molecular Clock Dating with Fossil Calibrations" from this repository.
#
# Run it inside the container (see README.md), from the top of the repository:
#
#   docker run --rm -v "$PWD":/work calibratedcpp-repro ./reproduce.sh TARGET [TARGET ...]
#   apptainer exec --bind "$PWD":/work --pwd /work calibratedcpp-repro.sif ./reproduce.sh TARGET
#
# Targets, cheapest first. Each writes to the same places as the step-by-step instructions in
# the READMEs under scripts/, so a rerun replaces the archived files: run it in a copy of the
# repository, or in a git clone and compare with `git status` / `git diff`.
#
#   unpack        unpack the MCMC outputs (.log, .trees) from the release's .zip files in
#                 release-assets/ and check them against outputs/SHA256SUMS; DOWNLOAD=1 fetches
#                 missing zips from the GitHub release first. Needed before everything below.
#   calibrations  write the calibrations of every analysis as Newick constraint trees for BEAUti
#                 (calibrations/) from the XMLs, and read them back with CalibrationForestParser
#   figures       every analysis figure of the paper and SI from the archived data, into
#                 figures/ under its number in the paper (minutes)
#   numbers       recompute every number quoted in the text and compare it with the text;
#                 exits with status 1 if any differs (about a minute)
#   all-quick     figures + numbers
#
#   treestats     tree statistics of the LPhy-vs-MCMC trees with TreeStat2 (Figs. S4, S5)
#   summaries     LogCombiner and TreeAnnotator on the archived felid and primate chains
#                 (combined traces, summary trees; about an hour, needs ~8 GB of memory)
#   benchmarks    the likelihood benchmarks and the Heled & Drummond comparison (Fig. 2, S3;
#                 about 1.5 hours; timings depend on the machine)
#   calibration-prior   LPhy draws and a 2e8-step BEAST chain of the calibration prior (Fig. S6b;
#                 about an hour)
#   lphy-vs-mcmc  10,000 LPhy trees and eight 2e7-step BEAST chains per scenario (Figs. S4, S5;
#                 a few hours with JOBS=8)
#   felids        the 30 felid chains (Fig. 3, S8), each with its seed in
#                 scripts/cats/felid_seeds.tsv
#                 (about 2-10 hours each; on a cluster use scripts/cats/run_felids_euler.sbatch)
#   primates      the primate chains (Fig. 4, S9, S10): 1e8-step chains of a 400-locus codon
#                 alignment, weeks of CPU time; prints what to run, see scripts/primates/README.md
#   well-calibrated  the 400 chains of the well-calibrated study (Fig. S7) on the archived simulated
#                 trees, then the figure (about 35 minutes each; on a cluster use
#                 scripts/validation/ade_gamma_well_calibrated_study/run_euler.sbatch). CHAIN_LENGTH
#                 and LOG_EVERY override 1e6 and 1e3. Finished chains are skipped.
#   well-calibrated-simulate  new simulated trees for it (the archived ones are moved aside; LPhy
#                 cannot draw the same ones again)
#
#   info          versions of everything in the container
#
# Environment: JOBS (parallel BEAST chains, default: number of CPUs), SEED (BEAST seed of the
# validation chains, default 20261217; the archived chains' seeds were not recorded, except the
# felids'; the well-calibrated study has its own, SEED_BASE), TMPDIR (scratch space).

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
S="$REPO/scripts"
O="$REPO/outputs"
H="${CALIBRATEDCPP_HOME:-/opt/calibratedcpp}"
JOBS="${JOBS:-$(nproc 2>/dev/null || echo 1)}"
SEED="${SEED:-20261217}"
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1765929600}"   # fixed PDF dates: reruns compare byte for byte
export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/matplotlib}"
export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"

log() { printf '\n\033[1m== %s\033[0m\n' "$*"; }
die() { echo "reproduce.sh: $*" >&2; exit 1; }
need_outputs() {
    [[ -f "$O/felids/reruns/cats-full_uniform_mrca_b3-rep1.log" ]] \
        || die "the MCMC outputs are not unpacked: run ./reproduce.sh unpack (see README.md)"
}
need_container() {
    [[ -d "$H/moddir" ]] || die "this target needs the CalibratedCPP build in the container ($H); see README.md"
}
scratch() { mktemp -d "${TMPDIR:-/tmp}/calibratedcpp.XXXXXX"; }
classpath() { ls "$@" | tr '\n' ':'; }

# ---------------------------------------------------------------- figures

# figure number -> file written by its script (relative to scripts/)
FIGURES=(
    "fig2_benchmark_figure.pdf                        validation/benchmark_figure.pdf"
    "fig3_cats_jsd_barplot.pdf                        cats/cats_jsd_barplot.pdf"
    "fig4_grid-codon-deepcal_Primates_age.pdf         primates/figures/grid-codon-deepcal_Primates_age.pdf"
    "figS3_likelihood_comparison.pdf                  validation/heled-and-drummond_validation_and_benchmark/validation_plot.pdf"
    "figS4_fixStem_distributions.pdf                  validation/lphy_vs_mcmc_validation/fixStem_distributions.pdf"
    "figS5_fix4Leaf_distributions.pdf                 validation/lphy_vs_mcmc_validation/fix4Leaf_distributions.pdf"
    "figS6b_mcmc_vs_lphy_comparison.pdf               validation/calibration_prior/mcmc_vs_lphy_comparison.pdf"
    "figS7a_adeGammaFixRoot_well_calibrated.pdf       validation/ade_gamma_well_calibrated_study/adeGammaFixRoot_well_calibrated.pdf"
    "figS7b_adeGammaFixStem_well_calibrated.pdf       validation/ade_gamma_well_calibrated_study/adeGammaFixStem_well_calibrated.pdf"
    "figS8_cats_comparison_plot.pdf                   cats/cats_comparison_plot.pdf"
    "figS9_grid-codon-deepcal_clade_ages.pdf         primates/figures/grid-codon-deepcal_clade_ages.pdf"
    "figS10_grid-codon-deepcal_node_distributions_cond.pdf primates/figures/grid-codon-deepcal_node_distributions_cond.pdf"
)

unpack() {
    log "Unpacking the MCMC outputs from the release's zips"
    "$PY" "$S/outputs_archive.py" unpack ${DOWNLOAD:+--download}
}

calibrations() {
    log "Constraint trees of the calibrations (calibrations/*.newick), checked with CalibrationForestParser"
    "$PY" "$S/calibrations/export_constraint_trees.py" --verify
}

figures() {
    need_outputs
    log "Fig. 2: benchmarks"
    "$PY" "$S/validation/heled-and-drummond_validation_and_benchmark/plot_output.py"
    "$PY" "$S/validation/heled-and-drummond_validation_and_benchmark/plot_scaling_benchmark.py"
    "$PY" "$S/validation/phylodata_calibration_forests/plot_benchmark.py"
    "$PY" "$S/validation/plot_benchmark_figure.py"

    log "Figs. 3, S8: felids"
    "$PY" "$S/cats/plot_output.py"

    log "Figs. 4, S9, S10: primates"
    bash "$S/primates/make_figures.sh"

    log "Figs. S4, S5: LPhy vs MCMC"
    "$PY" "$S/validation/lphy_vs_mcmc_validation/compare_distributions.py"

    log "Fig. S6b: calibration prior"
    "$PY" "$S/validation/calibration_prior/calibration_prior_comparison.py"

    log "Fig. S7: well-calibrated study"
    if ls "$O"/validation/ade_gamma_well_calibrated_study/*/logs/*.log >/dev/null 2>&1; then
        "$PY" "$S/validation/ade_gamma_well_calibrated_study/3-plot.py"
    else
        echo "skipped: its chains are not in this repository (run: ./reproduce.sh well-calibrated)"
    fi

    log "Collecting the figures in figures/ under their numbers in the paper"
    mkdir -p "$REPO/figures"
    local line name src
    for line in "${FIGURES[@]}"; do
        read -r name src <<<"$line"
        if [[ -f "$S/$src" ]]; then
            cp "$S/$src" "$REPO/figures/$name"
            echo "  figures/$name"
        else
            echo "  figures/$name: not made ($src missing)"
        fi
    done
    echo "Figs. 1, S1, S2 and S6a are illustrations (TikZ), not drawn from data."
}

numbers() {
    need_outputs
    log "Numbers in the text"
    "$PY" "$S/paper_numbers.py"
}

# ---------------------------------------------------------------- summaries of archived chains

treestats() {
    need_container; need_outputs
    log "Tree statistics (TreeStat2) of the LPhy-vs-MCMC trees"
    bash "$S/validation/lphy_vs_mcmc_validation/compute_tree_stats.sh" "$O/validation/lphy_vs_mcmc"
}

summaries() {
    need_container; need_outputs
    log "Felids: LogCombiner, 40% burn-in per chain"
    MODDIR="$H/moddir" bash "$S/cats/run_logcombiner.sh" "$O/felids/reruns" 40
    log "Primates: LogCombiner, 10% burn-in per chain, then TreeAnnotator (CA heights, CCD0)"
    rm -f "$O"/primates/combined/*-{log,trees}.stderr
    bash "$S/primates/run_logcombiner.sh" "$O/primates/data" 10
    bash "$S/primates/run_treeannotator.sh" -f "$O/primates/combined"
}

# ---------------------------------------------------------------- Java benchmarks and tests

benchmarks() {
    need_container
    local W BT cp hd pd
    W="$(scratch)"; BT="$H/beast-test"
    cp="$BT/classes:$BT/test-classes:$(classpath "$BT"/lib/*.jar)"
    hd="validation/calibratedcpp/heled-and-drummond_validation_and_benchmark"
    pd="validation/calibratedcpp/phylodata_calibration_forests"
    mkdir -p "$W/$hd" "$W/$pd" "$W/calibratedcpp-beast"
    cp "$S"/validation/phylodata_calibration_forests/*.newick "$W/$pd/"

    log "Likelihood comparison with Heled & Drummond (Fig. S3): CalibratedCoalescentPointProcessTest#heledAndDrummondComparison"
    (cd "$W/calibratedcpp-beast" && java -Xss32m -jar "$H"/junit/junit-platform-console-standalone-*.jar \
        execute --disable-banner --class-path "$cp" \
        --select-method 'calibratedcpp.CalibratedCoalescentPointProcessTest#heledAndDrummondComparison')
    cp "$W/$hd/validation_results.csv" "$S/validation/heled-and-drummond_validation_and_benchmark/"

    log "Calibrated CPP vs Heled & Drummond timing (Fig. 2a, about 50 minutes): LikelihoodBenchmark"
    (cd "$W" && java -Xss32m -cp "$cp" calibratedcpp.LikelihoodBenchmark)
    cp "$W/$hd/benchmark_results.csv" "$S/validation/heled-and-drummond_validation_and_benchmark/"

    log "Scaling with the number of leaves (Fig. 2): ScalingBenchmark"
    (cd "$W" && java -Xss32m -cp "$cp" calibratedcpp.ScalingBenchmark)
    cp "$W/$hd/scaling_benchmark.csv" "$S/validation/heled-and-drummond_validation_and_benchmark/"

    log "93 PhyloData calibration scenarios (Fig. 2): SimpleConstraintBenchmark"
    (cd "$W" && java -Xss32m -cp "$cp" calibratedcpp.SimpleConstraintBenchmark "$pd")
    cp "$W/$pd/benchmark_results.csv" "$S/validation/phylodata_calibration_forests/"

    rm -rf "$W"
    echo "Benchmark tables updated in scripts/validation/; redraw with ./reproduce.sh figures."
    echo "Timings depend on the machine: compare their ratios and scaling with the paper, not the times."
}

# ---------------------------------------------------------------- MCMC validation

run_beast() {   # run_beast OUTDIR XML [SEED]: one chain, output next to the XML's name in OUTDIR
    local out="$1" xml="$2" seed="${3:-$SEED}"
    (cd "$out" && beast -seed "$seed" -threads 1 -overwrite -prefix "$out/" "$xml" \
        > "$out/$(basename "$xml" .xml).beast.out" 2>&1) \
        && echo "  done $(basename "$xml")" || { echo "  FAILED $(basename "$xml") (see its .beast.out)" >&2; return 1; }
}
export -f run_beast
export SEED

calibration_prior() {
    need_container
    local VAL="$S/validation/calibration_prior" OUT="$O/validation/calibration_prior" W
    mkdir -p "$OUT"
    log "Fig. S6b: 50,000 draws from ConditionedMRCAPrior (CalibrationPriorValidationSampler)"
    W="$(scratch)"; mkdir -p "$W/calibratedcpp-lphy" "$W/validation/calibrationprior"
    (cd "$W/calibratedcpp-lphy" && java -cp "$H/lphy/test-classes:$H/lphy/lib/*" CalibrationPriorValidationSampler)
    cp "$W/validation/calibrationprior/lphy_wsim.tsv" "$OUT/"
    rm -rf "$W"
    log "Fig. S6b: BEAST XML (lphybeast convert, 2e8 steps) and chain"
    (cd "$OUT" && lphybeast convert -l 200000000 -le 50000 -o "$OUT/test_calibration_prior.xml" \
        "$VAL/test_calibration_prior.lphy")
    run_beast "$OUT" "$OUT/test_calibration_prior.xml"
    "$PY" "$VAL/calibration_prior_comparison.py"
}

lphy_vs_mcmc() {
    need_container
    local VAL="$S/validation/lphy_vs_mcmc_validation" OUT="$O/validation/lphy_vs_mcmc" base
    mkdir -p "$OUT"
    log "Figs. S4, S5: XMLs (lphybeast convert) and 10,000 LPhy trees (SLPhy) per scenario"
    for base in fixStem fixRoot fix4LeafStem fix4LeafRoot; do
        (cd "$OUT" && lphybeast convert -l 20000000 -le 2000 -o "$OUT/${base}MCMC.xml" "$VAL/${base}MCMC.lphy")
        (cd "$OUT" && lphybeast convert -conditionOnCalibrations false -l 20000000 -le 2000 \
            -o "$OUT/${base}MCMC_not_cond.xml" "$VAL/${base}MCMC.lphy")
        # SLPhy writes next to the model, so it runs on a copy in $OUT. No seed with -r: LPhy
        # would reset to it before every replicate.
        cp "$VAL/${base}MCMC.lphy" "$OUT/"
        (cd "$OUT" && slphy -r 10000 "${base}MCMC.lphy")
        rm "$OUT/${base}MCMC.lphy"
        mv "$OUT/${base}MCMC_tree.trees" "$OUT/${base}LPhy.trees"
        find "$OUT" -name "${base}MCMC_r*" -delete
    done
    log "Figs. S4, S5: eight 2e7-step chains, $JOBS at a time"
    printf '%s\n' "$OUT"/*MCMC.xml "$OUT"/*MCMC_not_cond.xml \
        | xargs -P "$JOBS" -I{} bash -c 'run_beast "$0" "$1"' "$OUT" {}
    treestats
    "$PY" "$VAL/compare_distributions.py"
}

# ---------------------------------------------------------------- felids

felids() {
    need_container
    local RUNS="$O/felids/reruns" SEEDS="$S/cats/felid_seeds.tsv"
    [[ -f "$SEEDS" ]] || die "no seed table $SEEDS"
    mkdir -p "$RUNS"
    log "Figs. 3, S8: $(($(wc -l < "$SEEDS") - 1)) felid chains (1e7 steps each), $JOBS at a time, with the seeds in scripts/cats/felid_seeds.tsv"
    echo "On a Slurm cluster, use scripts/cats/run_felids_euler.sbatch with SIF set (README.md) instead."
    felid_chain() {   # felid_chain <run folder> <analysis>-rep<k> <seed>: XML from scripts/cats/xmls
        local runs="$1" name="$2" seed="$3"
        cp "$S/cats/xmls/${name%-rep*}.xml" "$runs/$name.xml"
        run_beast "$runs" "$runs/$name.xml" "$seed"
    }
    export S; export -f felid_chain
    awk -F'\t' 'NR > 1 { print $1, $2 }' "$SEEDS" | xargs -P "$JOBS" -L1 bash -c 'felid_chain "$@"' _ "$RUNS"
    "$PY" "$S/cats/plot_output.py"
}

primates() {
    cat <<EOF
The primate chains are not rerun by this script: each of the 6 analyses x 5+ replicates is a
1e8-step chain on a 399,462-site codon alignment (several weeks of CPU time each; the paper's
chains were stopped between 1.3e7 and 6.2e7 steps, see scripts/primates/README.md).

To run one chain in the container (the XMLs are in scripts/primates/xmls/):

  mkdir -p outputs/primates/data && cd outputs/primates/data
  beast -seed 1 -threads 4 -prefix ./ ../../../scripts/primates/xmls/primates_codon_deepCal-rep1.xml

Then combine and summarise as in the paper (10% burn-in per chain) and redraw:

  ./reproduce.sh summaries figures numbers
EOF
}

# ---------------------------------------------------------------- well-calibrated study

well_calibrated_simulate() {
    need_container
    log "Fig. S7: simulate ${NREPS:-200} trees per scenario (SLPhy)"
    bash "$S/validation/ade_gamma_well_calibrated_study/1-simulate.sh" "${NREPS:-200}"
}

well_calibrated() {
    need_container; need_outputs
    local W="$S/validation/ade_gamma_well_calibrated_study"
    log "Fig. S7: one chain per simulated tree, $JOBS at a time"
    echo "On a Slurm cluster, use $W/run_euler.sbatch with SIF set (README.md) instead."
    bash "$W/2-runBEAST.sh" "$JOBS"
    "$PY" "$W/3-plot.py"
}

info() { calibratedcpp-info 2>/dev/null || die "not in the container"; }

usage() { sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; }

[[ $# -gt 0 ]] || { usage; exit 0; }
cd "$REPO"
for target in "$@"; do
    case "$target" in
        unpack) unpack ;;
        calibrations) calibrations ;;
        figures) figures ;;
        numbers) numbers ;;
        all-quick) figures; numbers ;;
        treestats) treestats ;;
        summaries) summaries ;;
        benchmarks) benchmarks ;;
        calibration-prior) calibration_prior ;;
        lphy-vs-mcmc) lphy_vs_mcmc ;;
        felids) felids ;;
        primates) primates ;;
        well-calibrated) well_calibrated ;;
        well-calibrated-simulate) well_calibrated_simulate ;;
        info) info ;;
        help|-h|--help) usage ;;
        *) usage; die "unknown target: $target" ;;
    esac
done
