# Scripts behind the figures of "Unbiased Molecular Clock Dating with Fossil Calibrations"

Every figure of the paper that comes from an analysis, with the script that draws it and the
data it reads. The quickest way to run any of them is `../reproduce.sh` in the container (see
`../README.md`), which runs these scripts in the right order with every tool at the right
version; this file and the READMEs in the folders below describe the individual steps.

The model code is CalibratedCPP; the commit used is recorded next to the scripts that need it:

- `validation/CALIBRATEDCPP_COMMIT`: the commit the validation scripts and inputs were copied
  from (5267d46), which is also the commit the container is built from;
- `cats/felid_seeds.tsv`: for each felid chain, the seed and the commit of the CalibratedCPP jars
  it ran with (ecfa68b for the calibrated tree prior, 5267d46 for the regular one, which added
  `conditionOnLeafCount`; the calibrated likelihood is the same in both). `../outputs/felids/reruns/moddir.sha256` lists every jar of
  the ecfa68b build. The jars themselves are not kept here.

All paths are relative to this folder. Outside the container, steps that run BEAST, LPhy or a
Java benchmark use the CalibratedCPP source in `../CalibratedCPP/` (override with
`CALIBRATEDCPP_REPO`; in the container it is `/opt/calibratedcpp/src`) and need Maven and a JDK
25. The felid and primate XMLs used in the paper are in `cats/xmls/` and `primates/xmls/`.
Combining and summarising runs uses BEAST 2.8's `logcombiner` and `treeannotator` from the PATH
(override with `LOGCOMBINER`, `TREEANNOTATOR`). Plotting needs Python (`requirements.txt`).

The felid chains were run on a Slurm cluster with `cats/run_felids_euler.sbatch`. With
`SIF=/path/to/calibratedcpp-repro.sif` it runs BEAST in the Apptainer image; without it, from
`cats/moddir-linux/`, a folder with the runtime jars of BEAST, CalibratedCPP and their
dependencies (with Linux JavaFX), built with `cats/build_moddir_linux.sh`. It runs from its own
folder and writes to `../outputs/felids/reruns`.

Each figure file is named after its number in the paper (`fig2_…`, `figS4_…`, with `a`/`b` for
figures made of two files), followed by the name the script gives it; `../reproduce.sh figures`
copies each script's output to that name in `../figures/`. The File column below gives the
figure's path in the manuscript sources.

The calibrations of every analysis are also in `../calibrations/` as constraint trees that
BEAUti can import, written by `calibrations/export_constraint_trees.py`.

## Numbers in the text

`paper_numbers.py` recomputes the numbers the text quotes (benchmark timings, the felid JS
divergences, medians, ESS and burn-in, the primate chain lengths, ESS, crown-Primates ages,
HPDs and probabilities, the RF distances, and the validation sample sizes) from the data
here, prints each beside the value in the text, and exits with status 1 if any disagrees:

    python3 paper_numbers.py [benchmarks|felids|primates|validation]

## Main text

| Figure | File | Script | Data |
|---|---|---|---|
| 1 | `fig1_panels.pdf` | illustration, not generated | |
| 2 | `ValidationFigures/fig2_benchmark_figure.pdf` | `validation/plot_benchmark_figure.py` (writes `benchmark_figure.pdf`) | `validation/heled-and-drummond_validation_and_benchmark/{benchmark_results,scaling_benchmark}.csv`, `validation/phylodata_calibration_forests/benchmark_results.csv` |
| 3 | `cats_analysis/fig3_cats_jsd_barplot.pdf` | `cats/plot_output.py` (pools the five chains of each analysis after 40% burn-in; writes `cats_jsd_barplot.pdf`) | the five replicates per analysis in `../outputs/felids/reruns/` (runs: `cats/run_felids_euler.sbatch`) |
| 4 | `primates_analysis/fig4_grid-codon-deepcal_Primates_age.pdf` | `primates/make_figures.sh` (writes `figures/grid-codon-deepcal_Primates_age.pdf`) | `../outputs/primates/` (see `primates/README.md`) |

## Supporting information

| Figure | File | Script | Data |
|---|---|---|---|
| S1 | `Tikz/figS1_CPP.pdf` | `Tikz/figS1_CPP.tex` (xelatex) | |
| S2 | `Tikz/figS2_permutation_and_gaps.pdf` | `Tikz/figS2_permutation_and_gaps.tex` (xelatex) | |
| S3 | `ValidationFigures/figS3_likelihood_comparison.pdf` | `validation/heled-and-drummond_validation_and_benchmark/plot_output.py` (writes `validation_plot.pdf`) | `validation_results.csv` in that folder, from the test `CalibratedCoalescentPointProcessTest#heledAndDrummondComparison` (see its README) |
| S4 | `ValidationFigures/figS4_fixStem_distributions.pdf` | `validation/lphy_vs_mcmc_validation/compare_distributions.py` (writes `fixStem_distributions.pdf`) | `../outputs/validation/lphy_vs_mcmc/`: BEAST and LPhy runs of the `.lphy` models (see its README) |
| S5 | `ValidationFigures/figS5_fix4Leaf_distributions.pdf` | same script (writes `fix4Leaf_distributions.pdf`) | same folder |
| S6a | `topology_consistent_priors/figS6a_calibration_prior_partitioned.pdf` | `topology_consistent_priors/figS6a_calibration_prior_partitioned.tex` (xelatex) | |
| S6b | `topology_consistent_priors/figS6b_mcmc_vs_lphy_comparison.pdf` | `validation/calibration_prior/calibration_prior_comparison.py` (writes `mcmc_vs_lphy_comparison.pdf`) | `../outputs/validation/calibration_prior/`: `lphy_wsim.tsv` and a BEAST run of `test_calibration_prior.lphy` (see its README) |
| S7a, S7b | `ValidationFigures/figS7{a,b}_adeGammaFix{Root,Stem}_well_calibrated.pdf` | `validation/ade_gamma_well_calibrated_study/3-plot.py` (writes `adeGammaFix{Root,Stem}_well_calibrated.pdf`) | `../outputs/validation/ade_gamma_well_calibrated_study/`: 200 simulated trees per scenario and one BEAST chain each (see its README) |
| S8 | `cats_analysis/figS8_cats_comparison_plot.pdf` | `cats/plot_output.py` as Fig. 3 (writes `cats_comparison_plot.pdf`) | as Fig. 3 |
| S9 | `primates_analysis/figS9_grid-codon-deepcal_clade_ages.pdf` | `primates/make_figures.sh` (writes `figures/grid-codon-deepcal_clade_ages.pdf`) | `../outputs/primates/` |
| S10 | `primates_analysis/figS10_grid-codon-deepcal_node_distributions_cond.pdf` | `primates/make_figures.sh` (writes `figures/grid-codon-deepcal_node_distributions_cond.pdf`) | `../outputs/primates/` |

All plots use the fonts and settings in `paper.mplstyle` (Helvetica; in the container, where
Helvetica is not available, its metric-compatible clone TeX Gyre Heros).

The meta-analysis of 93 calibration scenarios (complexity scores) is
`validation/phylodata_calibration_forests/`: the constraint trees, the benchmark table and its plot.

Each `validation/` folder has a README with the commands that produce its data.

## Not yet reproducible from this repository

- **The BEAST chains of the well-calibrated study (Fig. S7)** have not been run yet. Its models, XMLs and
  simulated trees are here; `../reproduce.sh well-calibrated` runs the chains and draws the figure (on a
  cluster, `validation/ade_gamma_well_calibrated_study/run_euler.sbatch`).
- **Seeds**: of the archived chains only the felids' recorded theirs, so the others reproduce statistically
  (same model, new seed), not sample for sample. The well-calibrated study's seeds are fixed by its scripts.
