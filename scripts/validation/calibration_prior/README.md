# Calibration Prior Validation

> **In this repository:** this folder holds the input (`test_calibration_prior.lphy`) and the plot script.
> Everything the steps below generate (the XML, the BEAST log and trees, `lphy_wsim.tsv`) goes to
> [`outputs/validation/calibration_prior/`](../../../outputs/validation/calibration_prior) at the top of the
> repository; the figure is written here. Run the commands from this folder after setting `VAL` and `OUT` as below.
> Commands that call `mvn` or `java` run in the CalibratedCPP source at the commit in
> [`../CALIBRATEDCPP_COMMIT`](../CALIBRATEDCPP_COMMIT), expected at `CalibratedCPP/` at the top of this repository.

```bash
VAL=$(pwd)                                                   # this folder: input and script
mkdir -p ../../../outputs/validation/calibration_prior
OUT=$(cd ../../../outputs/validation/calibration_prior && pwd)  # generated files
```

Validates the `CalibrationPrior` BEAST likelihood by comparing MCMC samples from
the BEAST XML against ages drawn directly from the equivalent LPhy `ConditionedMRCAPrior`
simulator.  Agreement between the two confirms that the likelihood and the simulator
are targeting the same distribution.

The validation uses 10 calibrated clades on 11 taxa.  Clade numbering matches
`calibrationprior_simulation.r` (clade 1 = root):

| Clade | Taxa         | Lower | Upper | Node type            |
|------:|:-------------|------:|------:|:---------------------|
|     1 | leaf 1–11    | 10.0  | 10.5  | lognormal (root)     |
|     2 | leaf 1–8     |  9.4  |  9.6  | truncated lognormal  |
|     3 | leaf 9–11    |  4.8  |  5.0  | truncated lognormal  |
|     4 | leaf 9–10    |  4.0  |  5.0  | Beta (overlaps 3)    |
|     5 | leaf 7–8     |  8.0  |  9.5  | Beta (overlaps 2)    |
|     6 | leaf 1–6     |  6.8  |  8.0  | truncated lognormal  |
|     7 | leaf 5–6     |  1.8  |  2.5  | truncated lognormal  |
|     8 | leaf 1–4     |  2.0  |  3.2  | truncated lognormal  |
|     9 | leaf 1–3     |  1.7  |  2.5  | Beta (overlaps 8)    |
|    10 | leaf 1–2     |  1.6  |  2.5  | Beta (overlaps 9)    |

## Files

| File | Description |
|:-----|:------------|
| `test_calibration_prior.lphy` | LPhy script — defines the same 10 calibrations via `ConditionedMRCAPrior` |
| `calibration_prior_comparison.py` | Python script — overlaid density plots comparing BEAST MCMC vs LPhy samples |
| `mcmc_vs_lphy_comparison.pdf` | Output comparison plots |
| `outputs/…/test_calibration_prior.xml` | BEAST 2.8 XML — samples tree topology under the `CalibrationPrior` likelihood |
| `outputs/…/test_calibration_prior.log` | BEAST MCMC log (MRCA ages, produced by running the XML) |
| `outputs/…/lphy_wsim.tsv` | LPhy simulated ages (produced by running the Java sampler) |

## Usage

### 1 - Generate BEAST XML with LPhyBeast

From the CalibratedCPP checkout (paths must be absolute: the forked process runs in
`calibratedcpp-lphybeast-launcher/`):

```bash
cd ../../../CalibratedCPP

mvn -pl calibratedcpp-lphybeast-launcher exec:exec -P-all \
  -Dlphybeast.args="convert -l 200000000 -le 50000 -o $OUT/test_calibration_prior.xml \
    $VAL/test_calibration_prior.lphy"
```

The chain is long because the nested clades 8–10 (leaves 1–4 ⊃ 1–3 ⊃ 1–2) mix slowly: their effective sample
size is about 9 per million steps, against well over 100 per million for the other clades. The default chain length
(1 000 000) gives an ESS of about 19 for these clades, and their coverage then differs from LPhy's by several
percentage points in either direction from run to run. 200 000 000 steps (about 40 minutes on an Apple M-series laptop) give an ESS
of about 1 500, and every clade then passes the comparison below. `convert` also writes the tree and calibrations it simulated (`test_calibration_prior_true_*`); they are not used.

### 2 — Run BEAST MCMC

From the CalibratedCPP checkout:

```bash
mvn -pl calibratedcpp-beast exec:exec \
  -Dbeast.args="-overwrite -prefix $OUT/ $OUT/test_calibration_prior.xml"
```

This produces `test_calibration_prior.log` with the age of each clade in columns `mrca.age(TaxonSet1)` …
`mrca.age(TaxonSet10)`. The TaxonSets are numbered in the order `convert` writes them, not by clade;
`calibration_prior_comparison.py` maps them to clades 1–10.

### 3 — Generate LPhy simulated samples

From the `calibratedcpp-lphy` module directory:

```bash
cd calibratedcpp-lphy
mvn test-compile exec:java \
  -Dexec.mainClass=CalibrationPriorValidationSampler \
  -Dexec.classpathScope=test
cp ../validation/calibrationprior/lphy_wsim.tsv $OUT/
```

This runs `ConditionedMRCAPrior.sample()` 50 000 times and writes `lphy_wsim.tsv` to the CalibratedCPP checkout's
`validation/calibrationprior/` (overwriting the copy there); copy it into `$OUT`.
Per-clade coverage is printed to stdout.

### 4 — Plot comparison

```bash
python calibration_prior_comparison.py
```

Requires `numpy`, `scipy`, `pandas`, `matplotlib`.
Reads the log and `lphy_wsim.tsv` from `outputs/validation/calibration_prior/` and writes
`mcmc_vs_lphy_comparison.pdf` into this folder, with overlaid density plots for each clade,
dashed lines at the calibration bounds, and a console table of coverage and t-test results.

## Interpreting results

Each plot shows the marginal distribution of a clade's MRCA age under:
- **BEAST MCMC** (orange) — posterior sampled by MCMC with the `CalibrationPrior` likelihood and no data
- **LPhy sim** (blue) — direct draws from `ConditionedMRCAPrior`

The two distributions should overlap closely.  The coverage printed to stdout
(fraction of samples falling within the calibration bounds) should be near 0.90
for all clades, since the default confidence level is 90%.
