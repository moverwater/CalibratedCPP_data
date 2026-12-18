# Data and scripts for "Unbiased Molecular Clock Dating with Fossil Calibrations"

Everything needed to reproduce the analyses, figures and numbers of the paper by Overwater, Li,
Harris, Bouckaert, Ho and Drummond: the BEAST XMLs and LPhy models of every analysis, the MCMC
outputs, the plotting and analysis scripts, the calibrations as constraint trees, and a Docker
image definition that pins every tool to the version used.

The method itself, the Calibrated Coalescent Point Process (CalibratedCPP), is a BEAST 2.8
package with LPhy and LPhyBEAST extensions: <https://github.com/BEAST2-Dev/CalibratedCPP>,
archived on Zenodo (<https://doi.org/10.5281/zenodo.25385347>). The container builds release v0.0.1
from source (commit `93ca540ad875d778d6e20b495957fcc8b3ead116`). Its code is the same as that of commit
`5267d462ce63a3b5c0c6aa1083a5a7259c848bf3`, which the scripts and the seed table refer to.

## Contents

| Path | What |
|---|---|
| `reproduce.sh` | one entry point for every step: `./reproduce.sh help` lists them |
| `Dockerfile`, `docker/` | the computing environment (see below) |
| `calibrations/` | the calibrations of every analysis as Newick constraint trees that BEAUti imports ([README](calibrations/README.md)) |
| `scripts/` | analysis and plotting scripts, BEAST XMLs (`cats/xmls/`, `primates/xmls/`) and LPhy models, with a figure-by-figure guide ([README](scripts/README.md)) |
| `outputs/` | MCMC outputs: felid chains, primate chains, validation runs. The `.log` and `.trees` files are in the release's `.zip` files (below); `outputs/SHA256SUMS` lists them all |
| `release-assets/` | where the `.zip` files go (not in git) |

The sequence data are in the BEAST XMLs; they were first published by Barnett et al. (2020,
felids) and Vanderpool et al. (2020, primates).

## MCMC outputs: the release's .zip files

The `.log` and `.trees` files (1.1 GB) are not in git. They are attached to the release of this
repository as `.zip` files, and archived with it on Zenodo
(<https://doi.org/10.5281/zenodo.25383448>). Each unpacks into `outputs/`:

| File | Size | Contents |
|---|---|---|
| `felids_chains.zip` | 278 MB | 30 felid chains, 6 analyses × 5 replicates (Fig. 3, S8) |
| `primates_chains.zip` | 56 MB | primate chains (Fig. 4, S9, S10) |
| `primates_combined.zip` | 30 MB | combined primate traces and trees (the summary trees, `.tree`, are in git) |
| `validation_lphy_vs_mcmc.zip` | 123 MB | LPhy draws and BEAST chains (Fig. S4, S5) |
| `validation_calibration_prior.zip` | 1.5 MB | calibration-prior chain and draws (Fig. S6b) |
| `ade_gamma_well_calibrated.zip` | 24 MB | well-calibrated study: simulated trees, true values and 400 chains (Fig. S7) |

Download them into `release-assets/` and run

    ./reproduce.sh unpack

which unpacks them and checks every file against `outputs/SHA256SUMS` (the zips themselves are
listed in `outputs/ASSETS.sha256`). `DOWNLOAD=1 ./reproduce.sh unpack` downloads missing zips
from the GitHub release first. The zips are deterministic: `python3 scripts/outputs_archive.py
pack` rebuilds the same bytes from the same files.

## The container

The image holds the tools, not the data: Java 25 (Temurin), CalibratedCPP with BEAST 2.8,
LPhy, LPhyBEAST, LogCombiner and TreeAnnotator (with CCD 1.2.0 for CCD0
summary trees), the CalibratedCPP benchmark and validation test classes with JUnit and JMH,
BEAST 2.7.7 with TreeStat2 0.2.0 (tree statistics), Python 3.14 with the packages in
`scripts/requirements.txt`, feast 11.0.1, and fonts. The repository is
mounted at `/work`.

Build it (10–20 minutes the first time; the image is 2.7 GB):

    docker build -t calibratedcpp-repro .

This fetches CalibratedCPP v0.0.1 from GitHub at its commit (`CALIBRATEDCPP_REF` in the
Dockerfile). To build from a local copy instead, such as the CalibratedCPP source archive from
Zenodo, unpacked:

    docker build --build-context calibratedcpp=/path/to/CalibratedCPP -t calibratedcpp-repro .

Run a step from the top of this repository (`--user` keeps the files you write owned by you):

    docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/work calibratedcpp-repro ./reproduce.sh figures numbers

`./reproduce.sh info` prints the version of everything in the image.

### Apptainer (clusters)

On a Linux x86_64 cluster, build the image for that platform, then convert it to an Apptainer
image (`.sif`):

    docker buildx build --platform linux/amd64 -t calibratedcpp-repro:amd64 --load .
    docker save calibratedcpp-repro:amd64 -o calibratedcpp-repro.tar
    apptainer build calibratedcpp-repro.sif docker-archive://calibratedcpp-repro.tar

Copy `calibratedcpp-repro.sif` to the cluster and run steps with

    apptainer exec --bind "$PWD":/work --pwd /work calibratedcpp-repro.sif ./reproduce.sh numbers

The two Slurm scripts run their chains in the image when `SIF` is set. Submit each from its own
folder:

    export SIF=$PWD/calibratedcpp-repro.sif
    (cd scripts/cats && sbatch run_felids_euler.sbatch)
    (cd scripts/validation/ade_gamma_well_calibrated_study && sbatch run_euler.sbatch)

Each writes a run record next to every chain (`*.run.txt`: seed, image, CalibratedCPP commit,
versions), which git ignores. The seeds of the paper's felid chains are in
`scripts/cats/felid_seeds.tsv`; chain *k* of the well-calibrated study has seed 20261216 + *k*.
The partition, time and memory requests in the `#SBATCH` lines are those of the
cluster the chains were run on; adjust them to yours.

## What reproduces what

Steps in the order of cost. "Archived data" means the step reads the outputs from the zips;
the expensive steps rerun the analyses themselves and write to the same places, so run them in
a separate clone and compare (`git status`, `git diff`).

| Step | Reproduces | Time |
|---|---|---|
| `unpack` | the archived MCMC outputs, checksummed | 1 min |
| `calibrations` | `calibrations/*.newick`, checked with CalibrationForestParser | 1 min |
| `figures` | Fig. 2, 3, 4, S3, S4, S5, S6b, S7, S8, S9, S10 from the archived data, into `figures/` | 1 min |
| `numbers` | every number quoted in the text, compared with the text | 1 min |
| `treestats` | the tree statistics behind Fig. S4, S5 (TreeStat2) | 10 min |
| `summaries` | combined traces and summary trees of the felid and primate chains | 1 h, 8 GB |
| `benchmarks` | Fig. 2 timings and the Heled & Drummond comparison (Fig. S3) | 1.5 h |
| `calibration-prior` | Fig. S6b data | 1 h |
| `lphy-vs-mcmc` | Fig. S4, S5 data | a few hours |
| `felids` | the 30 felid chains (Fig. 3, S8), each with its recorded seed | 2–10 h per chain |
| `well-calibrated` | Fig. S7: 2 × 200 chains on the archived simulated trees; chains that are already there are kept, so delete the `logs/` folders first to rerun them | 35–110 min per chain |
| `well-calibrated-simulate` | new simulated trees for Fig. S7, replacing the archived ones | minutes |
| `primates` | the primate chains (Fig. 4, S9, S10) | weeks of CPU; prints the commands |

Figures 1, S1, S2 and S6a are illustrations (TikZ), not generated from data.

## Citation

If you use these data or scripts, please cite the paper and the Zenodo record of this repository,
<https://doi.org/10.5281/zenodo.25383448> (see `CITATION.cff`).

## Licence

The data and scripts are released under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, see `LICENSE`). Some inputs come from earlier studies, so please credit those too if you
reuse them: the sequence alignments in the BEAST XMLs (Barnett et al. 2020; Vanderpool et al. 2020)
and the published calibrations in `scripts/validation/phylodata_calibration_forests/`, taken from
the PhyloData collection. CalibratedCPP itself is a separate work under the GNU General Public
License, version 3 or later.
