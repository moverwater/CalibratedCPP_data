# Calibrations as constraint trees

The node calibrations of every analysis in the paper, one Newick constraint tree per analysis,
in the format that BEAUti's CalibratedCPP calibration panel imports (*Import Newick*, or drag
the file onto the panel). The same format is read by `calibration.CalibrationForestParser`.

Each calibrated clade is an internal node annotated with its name and age bounds; taxa that are
in no calibrated clade hang off the root:

    ((A,B)[&name=clade1,lower=5.3,upper=10.3],C,D)[&name=root,lower=29,upper=35];

When the top node is not itself calibrated it is marked `[&virtualRoot=true]` and has no bounds.
Ages are in the units of the analysis (millions of years for the felids and primates).

| File | Analysis | Read from |
|---|---|---|
| `felids.newick` | Felidae (Fig. 3, S8): root and three clades; the same in all six analyses | `scripts/cats/xmls/*.xml` |
| `primates.newick` | Primates (Fig. 4, S9, S10): nine calibrations; the same in every calibration scheme and tree prior | `scripts/primates/xmls/*.xml` |
| `validation_fixStem.newick` | LPhy vs MCMC, 100 taxa, stem age fixed at 3 (Fig. S4) | `outputs/validation/lphy_vs_mcmc/fixStemMCMC*.xml` |
| `validation_fixRoot.newick` | LPhy vs MCMC, 100 taxa, root age fixed at 3 | `outputs/validation/lphy_vs_mcmc/fixRootMCMC*.xml` |
| `validation_fix4LeafStem.newick` | LPhy vs MCMC, 4 taxa, stem age fixed (Fig. S5) | `outputs/validation/lphy_vs_mcmc/fix4LeafStemMCMC*.xml` |
| `validation_fix4LeafRoot.newick` | LPhy vs MCMC, 4 taxa, root age fixed (Fig. S5) | `outputs/validation/lphy_vs_mcmc/fix4LeafRootMCMC*.xml` |
| `validation_calibration_prior.newick` | Calibration prior: ten clades on 11 taxa (Fig. S6) | `outputs/validation/calibration_prior/test_calibration_prior.xml` |
| `well_calibrated_fixRoot.newick` | Well-calibrated study, root calibrated (Fig. S7a) | `scripts/validation/ade_gamma_well_calibrated_study/lphyScripts/adeGammaFixRoot.lphy` |
| `well_calibrated_fixStem.newick` | Well-calibrated study, stem age fixed (Fig. S7b) | `scripts/validation/ade_gamma_well_calibrated_study/lphyScripts/adeGammaFixStem.lphy` |

In the LPhy models the uncalibrated taxa have no names; they are named `0`, `1`, … as LPhy
names them when it simulates.

## Regenerating and checking

    ./reproduce.sh calibrations

runs `scripts/calibrations/export_constraint_trees.py --verify`: it reads the calibrations from
the XMLs and LPhy models above (and checks that every analysis of a group uses the same ones and
that the clades are nested or disjoint), writes these files, then parses each with
CalibrationForestParser (`scripts/calibrations/CheckConstraintTrees.java`) and checks that the
clades, bounds and taxa come back unchanged.
