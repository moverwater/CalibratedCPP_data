# Well-calibrated study: age-dependent extinction with Gamma lifetimes, fixed trees

A well-calibrated simulation study [Mendes et al. 2025; Talts et al. 2020] of the calibrated
**age-dependent extinction** CPP (`CalibratedAgeDependentExtinctionTree` in LPhy,
`calibratedcpp.CalibratedAgeDependentExtinctionModel` in BEAST) with **Gamma-distributed species lifetimes**,
on **fixed trees** with **fixed calibration constraints**. It follows the design of the fixed-tree studies in the
age-dependent-extinction project: one XML per scenario that reads the simulated tree of each replicate from the tree
file, holds it fixed, and starts the chain at the true values. It has a root-conditioned and a
stem-conditioned calibration scenario.

> **In this repository:** this folder holds the models (`lphyScripts/`), the BEAST XMLs (`xmls/`) and the scripts.
> Everything they generate (simulations, BEAST logs, summaries) goes to
> [`outputs/validation/ade_gamma_well_calibrated_study/`](../../../outputs/validation/ade_gamma_well_calibrated_study)
> at the top of the repository, one folder per scenario; the figures are written here.
> In the container (`../../../README.md`) everything needed is in the image, and
> `../../../reproduce.sh well-calibrated` runs steps 2 and 3 on the archived simulations. Outside it,
> simulation uses the CalibratedCPP source at the commit in [`../CALIBRATEDCPP_COMMIT`](../CALIBRATEDCPP_COMMIT)
> (`CalibratedCPP/` at the top of this repository). BEAST runs from the jars in `../../cats/moddir-linux/` (built
> from the same commit by `../../cats/build_moddir_linux.sh`) plus feast 11.0.1, for `TreeFromNexusFile`.

## Model

Species are born at rate λ and live for a Gamma(shape *k*, scale θ) distributed time, so the extinction hazard
decreases with species age for *k* < 1, is constant for *k* = 1 and increases for *k* > 1. The model is
parameterised by the reproductive number *R*₀ = λ *k* θ (the expected number of daughter species per species).
Every extant species is sampled (ρ = 1) and every tree has *n* = 100 tips.

| Parameter | Prior (simulation and inference) |
|---|---|
| *R*₀ | 1 + LogNormal(−0.5, 0.5)  (supercritical; median 1.61) |
| shape *k* | LogNormal(0.5, 0.5)  (median 1.65; about 16% of draws have *k* < 1) |
| scale θ | LogNormal(−1.0, 0.5)  (median 0.37) |
| ρ | 1 (fixed) |

The chains sample *R*₀, *k* and θ. The results are reported for *k*, θ and two derived parameters: the mean
lifetime *k*θ (median about 0.6) and, in place of *R*₀, the speciation rate λ = *R*₀/(*k*θ).

## Scenarios

Both have three calibrated clades, one nested in another, with narrow calibration intervals, so the calibrated ages are
almost fixed. Calibrated ages are drawn from `ConditionedMRCAPrior` (90% of each age's mass in its interval).

| Scenario | Conditioning | Calibrations (interval) |
|---|---|---|
| `adeGammaFixStem` | origin (stem age) fixed at 3.2 | leaves 45–50 (0.32–0.34), nested in leaves 45–55 (0.86–0.88); leaves 87–90 (0.33–0.35) |
| `adeGammaFixRoot` | root calibrated (2.99–3.01) | leaves 45–51 (0.32–0.34), nested in leaves 45–52 (0.86–0.88); leaves 87–90 (0.33–0.35) |

## Inference (`xmls/<scenario>.xml`)

The XML reads tree `TREE_i` from the simulated tree file (feast `TreeFromNexusFile`) and holds it fixed (no tree
operators). The tree prior is the calibrated age-dependent extinction model conditioned on the three calibrated
clades (`conditionOnCalibrations="true"`), and on the origin, 3.2 (stem scenario), or on the root
(`conditionOnRoot="true"`, the same as the LPhy model's calibration on all 100 taxa). The calibrated ages are a
function of the fixed tree, so the calibration prior is a constant and is left out. *R*₀, *k* and θ are estimated
with the priors above, with an adaptive multivariate normal operator on their logs and a scale operator on each.

Each replicate is a run of the same XML with, passed by `-D`:

| Definition | Value |
|---|---|
| `trees` | `<out>/<scenario>/sim/<scenario>_tree.trees` |
| `tree_number` | replicate *i* (`TREE_i`; the log is `<scenario>-<i>.log`) |
| `init_R0`, `init_shape`, `init_scale` | the true values of replicate *i* (row `Sample = i` of `sim/<scenario>.log`), a draw from its posterior, so the chain starts in the stationary distribution |
| `chain_length`, `log_every` | optional, default 10⁶ and 10³ |

A 10⁶-step chain takes about 35 minutes on one Apple M-series core, and 10% is discarded as burn-in. The chains
are nearly independent at a spacing of 200 steps, so a 10⁶-step chain gives an effective sample size of about 900
per parameter.

## Steps

Run from this folder.

```bash
./1-simulate.sh 200          # 200 replicates per scenario -> outputs/.../<scenario>/sim/
./2-runBEAST.sh 8             # run locally, 8 chains at a time -> outputs/.../<scenario>/logs/
#   or on Euler (one chain per task, 2 x 200 tasks):  sbatch run_euler.sbatch
python3 3-plot.py             # summaries and figures
```

1. **`1-simulate.sh [NREPS] [scenario ...]`** runs SLPhy on each model in `lphyScripts/`. In one run it writes the
   true values (`<scenario>.log`, row `Sample = i`), the trees (`<scenario>_tree.trees`, `TREE_i`, with
   `[&stemAge=...]` in the stem scenario) and the calibrated ages (`<scenario>_r<i>_calibrations_calibrations.log`),
   so they match by construction. It checks that there are NREPS distinct replicates, and with `check_sim.py` that in
   every tree each calibrated clade is monophyletic with an MRCA age equal to its calibrated age, and the stem is
   older than the root. Never give SLPhy a seed for a multi-replicate run: it then duplicates the replicates. An
   existing `sim/`, and the chains run on it in `logs/`, are moved to `sim.bak-<time>` and `logs.bak-<time>`. The simulations are archived in
   `ade_gamma_well_calibrated.zip` (`../../../reproduce.sh unpack`), because SLPhy cannot regenerate the same
   replicates.
2. **`2-runBEAST.sh [JOBS]`** / **`run_euler.sbatch`** run one chain per replicate. `lib.sh` lists the chains
   (scenarios by name, replicates by `Sample`) and chain *k* gets seed `SEED_BASE + k` (default 20261216), the same
   locally and as Slurm array task *k*. `2-runBEAST.sh` skips finished chains, so it can be rerun;
   `run_euler.sbatch` writes a `.run.txt` record per chain and continues from the state file with `RESUME=1`.
   With `SIF` set, `run_euler.sbatch` runs in the Apptainer image. Outside the container both need the feast jar: by default `lib/feast-*.jar` in this folder, else feast 11.0.1 in `~/.m2`. To put it in
   `lib/` (e.g. before copying this folder to the cluster):
   `mvn dependency:copy -Dartifact=io.github.tgvaughan:feast:11.0.1 -DoutputDirectory=lib`.
   Other settings (`OUT`, `MODDIR`, `JAVA`, `CHAIN_LENGTH`, `LOG_EVERY`) are described in `lib.sh`.
3. **`3-plot.py [--burnin 0.1]`** computes, per replicate and parameter, the posterior rank of the true value, the
   median, the central 95% interval and the ESS, writes `<scenario>_summary.csv` into the scenario's output folder,
   prints the 50% and 95% coverage and the smallest ESS, and draws `<scenario>_well_calibrated.pdf` here:
   coverage against credibility level, the rank ECDF with its 95% simultaneous band, and median against truth, for
   λ, *k*, θ and the mean lifetime. They are SI Fig. S7; `../../../reproduce.sh figures`
   copies them to `figures/` under that number. Then repack the release zips with
   `python3 ../../outputs_archive.py pack`, so that they include the chains.

Python needs `numpy`, `scipy`, `pandas` and `matplotlib` (`../../requirements.txt`).

## What to expect

If the simulator and the likelihood agree, the ranks are uniform: the coverage points follow the diagonal and the
rank ECDF stays inside its band, for every parameter. A tree of 100 tips carries little information about the
lifetime shape, so the *k* and θ posteriors stay wide and their medians correlate only weakly with the truth;
the mean lifetime is well identified. Well-calibration does not need the parameters to be identifiable, only the
posterior to be correct.

A pilot on the first 100 replicates of each scenario with 10⁵-step chains (sampled every 200 steps, median ESS
about 450) gave 95% coverage between 0.92 and 0.95 for every parameter in both scenarios, and every rank ECDF
inside its band. The correlation of posterior median and truth was 0.91–0.93 for the mean lifetime, 0.5–0.6 for
*R*₀ and 0.4–0.7 for *k* and θ.
