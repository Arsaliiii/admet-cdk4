# ADMET prediction and CDK4 series profiling

## Summary
Models for aqueous solubility, hERG inhibition and CYP3A4 inhibition were trained on public benchmark data (TDC) and evaluated with scaffold splits against a MW + logP baseline. They were then applied to 1,909 curated CDK4 compounds from project 3. The CDK4 series lies further from the training data than the scaffold-split test sets did, so benchmark performance does not carry over. Predictions are used as within-series rankings only. No prediction was validated experimentally.

## Data and cleaning
Source: TDC `Solubility_AqSolDB`, `hERG`, `CYP3A4_Veith`. Standardization: RDKit cleanup, largest fragment, neutralization, round-trip check. Organic-element filter (H, C, N, O, F, P, S, Cl, Br, I; Na/K/Li/Mg/Ca allowed as counterions in raw SMILES). Duplicates on standardized SMILES: conflicting groups dropped, agreeing groups merged (mean for regression; spread limit 1.0 log unit).

| Endpoint | Before | After | non_organic | size_filter | conflicting_duplicate | standardize_failed | Merged |
|---|---|---|---|---|---|---|---|
| Solubility | 9982 | 8948 | 510 | 229 | 211 | 1 | 83 |
| hERG | 655 | 605 | 3 | n/a | 18 | 0 | 29 |
| CYP3A4 | 12328 | 12216 | 84 | n/a | 2 | 0 | 26 |

Dropped solubility rows are metal salts, silicates and siloxanes, borate esters and sub-5-heavy-atom solvents. Boronic acids and silanes are therefore out of scope. Size filter (5 to 100 heavy atoms) applies to solubility only.

## Methods
- Features: Morgan (r=2, 2048 bits) + RDKit descriptors, median imputation fitted on train only.
- Split: randomized Bemis-Murcko scaffold split, 80/20. Seeds: solubility 5, hERG 20, CYP3A4 5.
- Models: random forest (300 trees), HistGradientBoosting (300 iterations, lr 0.05), MW + logP random forest baseline. No hyperparameter tuning.
- Final model per endpoint chosen by paired comparison across seeds on the same splits.

## Results (scaffold split, mean ± std over seeds)

| Endpoint | Metric | RF | HGB | MW+logP | Chosen |
|---|---|---|---|---|---|
| Solubility | RMSE | 1.104 ± 0.052 | 1.050 ± 0.035 | 1.530 ± 0.048 | HGB |
| | R² | 0.793 ± 0.041 | 0.813 ± 0.034 | 0.605 ± 0.063 | |
| hERG | AUROC | 0.865 ± 0.040 | 0.836 ± 0.039 | 0.751 ± 0.057 | RF |
| | MCC | 0.551 ± 0.107 | 0.528 ± 0.091 | 0.444 ± 0.102 | |
| CYP3A4 | AUROC | 0.890 ± 0.009 | 0.910 ± 0.007 | 0.752 ± 0.018 | HGB |
| | MCC | 0.598 ± 0.016 | 0.640 ± 0.012 | 0.342 ± 0.034 | |

Paired HGB minus RF: solubility RMSE -0.054 (HGB better in 5/5 seeds), hERG AUROC -0.030 (HGB better in 2/20), CYP3A4 AUROC +0.020 (5/5).

## Applicability domain
Error versus max Tanimoto similarity to the training set (chosen model, pooled test predictions).

| Similarity | Solubility RMSE | CYP3A4 AUROC |
|---|---|---|
| < 0.4 | 1.089 | 0.883 |
| 0.4 to 0.6 | 1.085 | 0.885 |
| 0.6 to 0.8 | 0.910 | 0.939 |
| >= 0.8 | 0.778 | 0.962 |

Error falls with similarity for solubility (break near 0.6) and CYP3A4. hERG shows no consistent trend, so similarity is not a usable reliability flag there.

## CDK4 series profile (n = 1,909)

| Endpoint | Median max-sim (CDK4) | Median max-sim (scaffold-split test) | Low-confidence share (sim < 0.4) |
|---|---|---|---|
| Solubility | 0.27 | 0.47 | 91% |
| hERG | 0.23 | 0.39 | 99% |
| CYP3A4 | 0.31 | 0.48 | 85% |

- hERG predictions are saturated (5th percentile 0.47, median 0.77), so 93% of compounds exceed 0.5. Binary hERG flags are not informative. Within-series percentiles are used instead.
- Predicted solubility correlates with cLogP (Spearman -0.68). CYP3A4 and hERG correlate weakly with cLogP (0.33, 0.37). Predicted hERG correlates with pIC50 (0.25).
- Shortlist (thresholds are variables in `admet/summarize.py`): pIC50 in top quartile → no PAINS → not high-variance → Lipinski violations ≤ 1 → hERG percentile ≤ 0.5 → solubility percentile ≥ 0.5. Attrition: 1909 → 502 → 451 → 444 → 403 → 125 → 64.

## Limitations
- CDK4 compounds are mostly outside the training domain; no experimental ADMET data was used to validate the predictions on this series.
- Scaffold-split test sets exclude acyclic molecules (they share one empty scaffold and always go to train), so solubility metrics describe ring-containing molecules.
- AqSolDB is dominated by industrial and environmental chemicals, not drug-like space.
- Parent-form standardization removes salt effects on solubility; conflicting salt-form duplicates were dropped.
- Class probabilities are uncalibrated; 0.5 is a rank-based cut.
- Seeds share molecules across splits, so paired standard deviations are optimistic. Model choice used the same splits as scoring, with only two candidates and no tuning.
- Stereochemistry kept; enantiomers are separate rows.
- Shortlist thresholds are arbitrary and the list is sensitive to them.

## Reproducibility
`python -m admet.standardize`, `python -m admet.baseline <endpoint>`, `python -m admet.domain <endpoint>`, `python -m admet.profile <csv> <smiles-col>`, `python admet/summarize.py`, `python -m pytest`.
- Results were produced in a conda environment (Python 3.12.16) in which numpy 1.26.4, pandas 2.3.3, rdkit 2023.9.6 and scikit-learn 1.2.2 were installed from PyPI. The provided environment.yml and Dockerfile use Python 3.11 with conda-forge builds of the same library versions, because conda-forge has no Python 3.12 build of scikit-learn 1.2.2. Tests pass in the container; numeric results were not regenerated there.