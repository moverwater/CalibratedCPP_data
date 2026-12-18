# LPhy vs MCMC validation

> **In this repository:** this folder holds the inputs (`*.lphy`) and the scripts. Everything the steps below
> generate (XMLs, LPhy and BEAST trees and logs, tree statistics) goes to
> [`outputs/validation/lphy_vs_mcmc/`](../../../outputs/validation/lphy_vs_mcmc) at the top of the repository;
> the figures are written here. Run the commands from this folder after setting `VAL` and `OUT` as below.
> Commands that call `mvn` or `java` run in the CalibratedCPP source at the commit in
> [`../CALIBRATEDCPP_COMMIT`](../CALIBRATEDCPP_COMMIT), expected at `CalibratedCPP/` at the top of this repository.

```bash
VAL=$(pwd)                                              # this folder: inputs and scripts
mkdir -p ../../../outputs/validation/lphy_vs_mcmc
OUT=$(cd ../../../outputs/validation/lphy_vs_mcmc && pwd)  # generated files
```

Validates `CalibratedCPPTree` by checking that its forward-simulation prior
matches the BEAST sample-from-prior posterior (via Welch's t-test) for four
scenarios.

## Scenarios

| ID                     | n    | λ   | μ | ρ   | Condition    | Calibrations                                                         |
|------------------------|------|-----|---|-----|--------------|----------------------------------------------------------------------|
| `fixStem`              | 100  | 2.0 | 1 | 0.1 | stemAge = 3  | (leaf_1,leaf_2)=1, leaf_45–51=1.2, leaf_45–55=1.5, leaf_87–90=2    |
| `fixRoot`              | 100  | 2.0 | 1 | 0.1 | rootAge = 3  | all 100 taxa = 3, (leaf_1,leaf_2)=1, leaf_45–51=1.2, leaf_45–55=1.5, leaf_87–90=2 |
| `fix4LeafStem`         | 4    | 2.0 | 1 | 0.5 | stemAge = 3  | leaf_1–2=1                                                          |
| `fix4LeafRoot`         | 4    | 2.0 | 1 | 0.5 | rootAge = 3  | all 4 taxa = 3, leaf_1–2=1                                          |

Each scenario is run both conditioned and unconditioned (`conditionOnCalibrations="false"`)
to confirm that, with the rates and calibration ages fixed, conditioning leaves the distribution unchanged.

---

## Prerequisites

| Requirement | Notes |
|---|---|
| Java 25 | Must be the JDK used by Maven (see developer guide) |
| CalibratedCPP built | `mvn install -DskipTests` from repo root |
| BEAST + `applauncher` | On `$PATH` |
| Python ≥ 3.9 | `numpy`, `scipy`, `matplotlib` |

---

## Step 1 — Generate BEAST XMLs and LPhy trees

From the CalibratedCPP checkout, run `lphybeast convert` for each scenario to produce the BEAST XML, then LPhy's
command-line simulator `SLPhy` to forward-simulate 10 000 trees. The SLPhy output is named `<base>_tree.trees`; rename
it to match the `LPhy` convention.

The `_not_cond` XMLs are the same scenarios with `conditionOnCalibrations="false"`: the same `convert` command with
`-conditionOnCalibrations false` and output name `<base>_not_cond.xml`.

At this CalibratedCPP commit `calibratedcpp-lphy-studio` has no `exec:exec` configuration, so SLPhy
(`lphy.core.simulator.SLPhy`) is run with `java` on the classpath of `calibratedcpp-lphy`, which Maven writes to
`$OUT/lphy.cp`. SLPhy writes its output next to the `.lphy` file (not to the working directory), so it is
run on a copy of the model in `$OUT`. In the container, `../../../reproduce.sh lphy-vs-mcmc` runs this whole step
with the `lphybeast` and `slphy` commands.

Do not pass `-seed` when simulating with `-r`: LPhy resets to the same seed before every replicate, so the trees are not independent.

```bash
cd ../../../CalibratedCPP
REPO=$(pwd)

# classpath for SLPhy: the calibratedcpp-lphy jar (from `mvn install -DskipTests`) and its dependencies
mvn -q -pl calibratedcpp-lphy dependency:build-classpath -Dmdep.outputFile=$OUT/lphy.cp
CP="$REPO/calibratedcpp-lphy/target/calibratedcpp-lphy-0.0.1-SNAPSHOT.jar:$(cat $OUT/lphy.cp)"

for base in fixStem fixRoot fix4LeafStem fix4LeafRoot; do
    mvn -pl calibratedcpp-lphybeast-launcher exec:exec -P-all \
      -Dlphybeast.args="convert -l 20000000 -le 2000 -o $OUT/${base}MCMC.xml $VAL/${base}MCMC.lphy"
    mvn -pl calibratedcpp-lphybeast-launcher exec:exec -P-all \
      -Dlphybeast.args="convert -conditionOnCalibrations false -l 20000000 -le 2000 -o $OUT/${base}MCMC_not_cond.xml $VAL/${base}MCMC.lphy"
    cp $VAL/${base}MCMC.lphy $OUT/
    java -cp "$CP" lphy.core.simulator.SLPhy -r 10000 $OUT/${base}MCMC.lphy
    mv $OUT/${base}MCMC_tree.trees $OUT/${base}LPhy.trees
    rm $OUT/${base}MCMC.lphy
    find $OUT -name "${base}MCMC_r*" -delete
done
```

`convert` also writes the tree and calibrations it simulated (`<base>MCMC_true_*`, `<base>MCMC_not_cond_true_*`); they
are not used below.

---

## Step 2 — Run BEAST sample-from-prior

Run all eight XMLs (four conditioned + four unconditioned).
Each run samples the prior (no alignment); chain = 20 M, logged every 2 000 steps → 10 000 trees.

```bash
cd ../../../CalibratedCPP

mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fixStemMCMC.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fixStemMCMC_not_cond.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fixRootMCMC.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fixRootMCMC_not_cond.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fix4LeafStemMCMC.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fix4LeafStemMCMC_not_cond.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fix4LeafRootMCMC.xml"
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite -prefix $OUT/ $OUT/fix4LeafRootMCMC_not_cond.xml"
```

Produces one `.trees` file per XML (8 files total).

---

## Step 3 — Compute tree statistics

Uses BEAST's `TreeStat2` (via `applauncher`) to compute tree length, height,
gamma, Colless, B1, and cherry count for every .trees file.

```bash
bash compute_tree_stats.sh
```

Reads the `.trees` files in `outputs/validation/lphy_vs_mcmc/` (or a folder given as the first argument) and
writes one `*.treestreestats.log` file next to each (12 files total).

## Step 4 — Visualise distributions

```bash
python compare_distributions.py
```

Reads the `*.treestreestats.log` files from `outputs/validation/lphy_vs_mcmc/` (or `--data-dir`) and writes
three PDFs into this folder:
- `fixStem_distributions.pdf`
- `fixRoot_distributions.pdf`
- `fix4Leaf_distributions.pdf`  (combined 2×3 figure, both 4-leaf scenarios)

Also prints Welch's t-test p-values to stdout for each statistic and scenario.

---

## Quick-reference: expected output files

In `outputs/validation/lphy_vs_mcmc/`:

```
fixStemMCMC.xml                              ← generated by Step 1 (lphybeast convert)
fixRootMCMC.xml
fix4LeafStemMCMC.xml
fix4LeafRootMCMC.xml
fixStemMCMC_not_cond.xml                     ← generated by Step 1 (`-conditionOnCalibrations false`)
fixRootMCMC_not_cond.xml
fix4LeafStemMCMC_not_cond.xml
fix4LeafRootMCMC_not_cond.xml

fixStemLPhy.trees                            ← generated by Step 1 (SLPhy)
fixRootLPhy.trees
fix4LeafStemLPhy.trees
fix4LeafRootLPhy.trees

fixStemMCMC.trees                            ← output of BEAST runs (Step 2)
fixStemMCMC_not_cond.trees
fixRootMCMC.trees
fixRootMCMC_not_cond.trees
fix4LeafStemMCMC.trees
fix4LeafStemMCMC_not_cond.trees
fix4LeafRootMCMC.trees
fix4LeafRootMCMC_not_cond.trees

fixStemLPhy.treestreestats.log               ← output of compute_tree_stats.sh (Step 3)
fixRootLPhy.treestreestats.log
fix4LeafStemLPhy.treestreestats.log
fix4LeafRootLPhy.treestreestats.log
fixStemMCMC.treestreestats.log
fixStemMCMC_not_cond.treestreestats.log
fixRootMCMC.treestreestats.log
fixRootMCMC_not_cond.treestreestats.log
fix4LeafStemMCMC.treestreestats.log
fix4LeafStemMCMC_not_cond.treestreestats.log
fix4LeafRootMCMC.treestreestats.log
fix4LeafRootMCMC_not_cond.treestreestats.log
```

In this folder:

```
fixStem_distributions.pdf                    ← output of compare_distributions.py (Step 4)
fixRoot_distributions.pdf
fix4Leaf_distributions.pdf
```
