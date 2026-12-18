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
- Features: Morgan (r=2, 2048 bits, `includeChirality=True`) + RDKit descriptors, median imputation fitted on train only. Chirality was added after external review; see Robustness checks.
- Split: randomized Bemis-Murcko scaffold split, 80/20. Scaffolds are computed without chirality, so stereoisomers always fall on the same side of the split. Seeds: solubility 5, hERG 20, CYP3A4 5.
- Models: random forest (300 trees), HistGradientBoosting (300 iterations, lr 0.05), MW + logP random forest baseline. No hyperparameter tuning.
- Final model per endpoint chosen by paired comparison across seeds on the same splits.

## Results (scaffold split, mean ± std over seeds)

| Endpoint | Metric | RF | HGB | MW+logP | Chosen |
|---|---|---|---|---|---|
| Solubility | RMSE | 1.107 ± 0.052 | 1.050 ± 0.043 | 1.530 ± 0.048 | HGB |
| | R² | 0.792 ± 0.042 | 0.813 ± 0.038 | 0.605 ± 0.063 | |
| hERG | AUROC | 0.865 ± 0.042 | 0.836 ± 0.041 | 0.751 ± 0.057 | RF |
| | MCC | 0.551 ± 0.105 | 0.547 ± 0.076 | 0.444 ± 0.102 | |
| CYP3A4 | AUROC | 0.889 ± 0.010 | 0.909 ± 0.009 | 0.752 ± 0.018 | HGB |
| | MCC | 0.588 ± 0.024 | 0.643 ± 0.019 | 0.342 ± 0.034 | |

Paired HGB minus RF: solubility RMSE -0.056 (HGB better in 5/5 seeds), hERG AUROC -0.029 (HGB better in 1/20), CYP3A4 AUROC +0.021 (5/5).

## Applicability domain
Error versus max Tanimoto similarity to the training set (chosen model, pooled test predictions).

| Similarity | Solubility RMSE | CYP3A4 AUROC |
|---|---|---|
| < 0.4 | 1.085 | 0.882 |
| 0.4 to 0.6 | 1.081 | 0.889 |
| 0.6 to 0.8 | 0.925 | 0.937 |
| >= 0.8 | 0.772 | 0.959 |

Error falls with similarity for solubility (break near 0.6) and CYP3A4. hERG shows no consistent trend (AUROC 0.847, 0.885, 0.753 and 1.000 on 66 compounds in the top bin), so similarity is not a usable reliability flag there.

## Classification metrics (hERG, CYP3A4)
Threshold 0.5, mean ± std over seeds, scaffold splits. Prevalence of the positive class: hERG 0.68 (121 test compounds per seed), CYP3A4 0.40 (2,443).

| Endpoint (model) | Sensitivity | Specificity | FNR | Precision | PR-AUC | Brier | Spec. at 95% sens. |
|---|---|---|---|---|---|---|---|
| hERG (RF) | 0.920 ± 0.034 | 0.586 ± 0.124 | 0.080 ± 0.034 | 0.829 ± 0.040 | 0.921 ± 0.031 | 0.133 ± 0.017 | 0.480 ± 0.139 |
| hERG (MW+logP) | 0.869 ± 0.042 | 0.550 ± 0.122 | 0.131 ± 0.042 | 0.809 ± 0.030 | 0.835 ± 0.034 | 0.176 ± 0.019 | 0.377 ± 0.121 |
| CYP3A4 (HGB) | 0.779 ± 0.018 | 0.862 ± 0.024 | 0.221 ± 0.018 | 0.788 ± 0.018 | 0.865 ± 0.014 | 0.118 ± 0.007 | 0.637 ± 0.023 |
| CYP3A4 (MW+logP) | 0.625 ± 0.034 | 0.720 ± 0.031 | 0.375 ± 0.034 | 0.594 ± 0.020 | 0.629 ± 0.024 | 0.205 ± 0.010 | 0.361 ± 0.033 |

A constant prediction at the prevalence gives a Brier score of 0.218 (hERG) and 0.239 (CYP3A4). The hERG model is a high-sensitivity, low-specificity screen: it flags most compounds as blockers, which is consistent with the saturated CDK4 predictions. CYP3A4 HGB is well calibrated on the test sets (predicted and observed rates within 0.03 in most bins); hERG RF is overconfident for predicted probabilities between 0.2 and 0.6 (for example 0.36 predicted vs 0.26 observed). Calibration tables are in `out/herg_calibration_rf_full.csv` and `out/cyp3a4_calibration_hgb_full.csv`. This is benchmark calibration only and does not transfer to the CDK4 series.


## CDK4 series profile (n = 1,909)

| Endpoint | Median max-sim (CDK4) | Median max-sim (scaffold-split test) | Share with sim < 0.4 |
|---|---|---|---|
| Solubility | 0.27 | 0.46 | 92% |
| hERG | 0.23 | 0.37 | 99% |
| CYP3A4 | 0.31 | 0.47 | 85% |

The `*_conf` columns in the output files are similarity tiers (low, medium, high by max Tanimoto), not validated reliability estimates. For hERG they carry almost no information (1891 low, 13 medium, 5 high).

- hERG predictions are saturated (5th percentile 0.47, median 0.77), so 94% of compounds exceed 0.5. Binary flags are uninformative for all three endpoints (low solubility 70%, hERG risk 94%, CYP3A4 inhibitor 69%). Within-series percentiles are used instead.
- Predicted solubility correlates with cLogP (Spearman -0.67). CYP3A4 and hERG correlate weakly with cLogP (0.39, 0.35). Predicted hERG correlates with pIC50 (0.24).
- Shortlist (thresholds are variables in `admet/summarize.py`): pIC50 in top quartile → no PAINS → not high-variance → Lipinski violations ≤ 1 → hERG percentile ≤ 0.5 → solubility percentile ≥ 0.5. Attrition: 1909 → 502 → 451 → 444 → 403 → 123 → 63.
- CYP3A4 is predicted and reported (`cyp3a4_pred`, `cyp3a4_pct`) but is not a selection criterion. Gating on CYP3A4 percentile ≤ 0.5 would reduce the shortlist from 63 to 42.

## Robustness checks (added after external review)

**Stereochemistry.** Morgan fingerprints previously ignored chirality, so all stereoisomers of a structure shared one vector. This affected every stereo group in the cleaned data (268 solubility, 47 hERG, 185 CYP3A4 groups) and 38 groups in the CDK4 series (`admet/count_stereo.py`). Labels disagreed within only 22, 5 and 6 of those groups (`admet/check_label_conflict.py`). After switching to `includeChirality=True`, every benchmark metric moved by less than one seed standard deviation and model choices did not change.

**Retrain stability.** On the CDK4 series the change shifted predictions (mean absolute difference 0.23 log units for solubility, 0.03 for hERG probability, 0.08 for CYP3A4 probability). The pipeline is deterministic (two identical runs agree exactly), so this is a response to the feature change. The shortlist went from 64 to 63 compounds; 53 of the original 64 were retained. Predictions on compounds this far from the training data are sensitive to small changes in the training features.

**Threshold sensitivity** (`admet/sensitivity.py`, `out/threshold_sensitivity.csv`). Shortlist size for hERG percentile maximum (rows) and solubility percentile minimum (columns), with the other filters fixed (403 compounds after them):

| hERG max \ sol min | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 |
|---|---|---|---|---|---|
| 0.3 | 43 | 38 | 35 | 32 | 26 |
| 0.4 | 61 | 53 | 47 | 43 | 32 |
| 0.5 | 84 | 72 | **63** | 54 | 38 |
| 0.6 | 130 | 112 | 100 | 80 | 56 |
| 0.7 | 192 | 166 | 144 | 115 | 78 |

The shortlist size ranges from 26 to 192 depending on the cutoffs, so it should be read as a ranking, not a fixed list.

**CHEMBL5196505** (the compound with the best joint ADMET percentiles) is retained in every cell of the grid and in both fingerprint versions. Its hERG probability sits at 0.49 to 0.50, but because predicted hERG is saturated this is the 6th percentile of the series. Its solubility percentile is 0.73 and its CYP3A4 percentile 0.15.

**Censored potency values.** 352 of 1,909 compounds have a non-exact pIC50 (246 `<`, 105 `>`, 1 `<=`). Relations are expressed in pIC50 space (flipped from IC50 in project 3). 101 of the 502 compounds above the potency cutoff carry a `>` relation, so their true pIC50 is at least their bound, which equals the cutoff. The cutoff (7.699) is identical with and without censored values, and 2 of the 63 shortlisted compounds are censored. Compounds with a `>` bound below the cutoff are excluded even though their true value could be higher, which is conservative.

## Limitations
- CDK4 compounds are mostly outside the training domain; no experimental ADMET data was used to validate the predictions on this series.
- Scaffold-split test sets exclude acyclic molecules (they share one empty scaffold and always go to train), so solubility metrics describe ring-containing molecules.
- AqSolDB is dominated by industrial and environmental chemicals, not drug-like space.
- Parent-form standardization removes salt effects on solubility and conflicting salt-form duplicates were dropped; experimental conditions (pH, temperature) are not available to separate them.
- Probabilities are calibrated on the scaffold-split test sets only (hERG RF is overconfident at mid-range probabilities); on the CDK4 series, calibration is unknown and 0.5 is used as a rank-based cut. The hERG test sets are small (121 compounds per seed), so these estimates are noisy.
- No per-prediction uncertainty is estimated; the similarity tiers are a coarse proxy and are not informative for hERG.
- Seeds share molecules across splits, so paired standard deviations are optimistic. Model choice used the same splits as scoring, with only two candidates and no tuning.
- Shortlist thresholds are arbitrary and the list is sensitive to them (see Robustness checks).
- The shortlist is ranked on CDK4/cyclin D1 pIC50 only and does not consider selectivity or scaffold diversity. 15 of the 63 shortlisted compounds (24%, against 1.4% of the series) contain a flavopiridol-type core (5,7-dihydroxychromone/chromanone with an N-methyl-3-hydroxypiperidin-4-yl group), a known pan-CDK chemotype. One of them, CHEMBL5196505, has reported IC50 values of 0.08 nM against CDK1/cyclin B, 1.07 nM against CDK2/cyclin E and 2.07 nM against CDK4/cyclin D1. ChEMBL holds no measured ADME or toxicity data for it (three binding records, all from a review article). Its predicted solubility (log S -3.88) and CYP3A4 non-inhibitor call agree with SwissADME (ESOL log S -3.83; CYP3A4 inhibitor: no), which is a consistency check against another model, not experimental validation.

## Future work
- Nested scaffold cross-validation, or an external held-out test set, to separate model selection from evaluation.
- Ablation (Morgan only, descriptors only, combined) and a factorial comparison of fingerprint settings; a nearest-neighbour similarity baseline.
- Conformal or ensemble-based uncertainty estimates.
- External validation on kinase inhibitors, including ranking within a chemical series.
- Censoring-aware potency handling and condition-aware standardization.
- Selectivity filtering (CDK1/CDK2/CDK6 data) and scaffold-diversity selection

## Reproducibility
`python -m admet.standardize`, `python -m admet.baseline <endpoint>`, `python -m admet.domain <endpoint>`, `python -m admet.profile <csv> <smiles-col>`, `python admet/summarize.py`, `python admet/sensitivity.py`, `python -m pytest`, `python admet/herg_metrics.py <endpoint> <model>`.
Diagnostics: `python admet/count_stereo.py <csv> <smiles-col>`, `python admet/check_label_conflict.py <csv> <cls|reg>`.
- Feature matrices are cached in `data/feat_<endpoint>.npz`; delete them after any change to `admet/features.py`.
- Results were produced in a conda environment (Python 3.12.16) in which numpy 1.26.4, pandas 2.3.3, rdkit 2023.9.6 and scikit-learn 1.2.2 were installed from PyPI. The provided environment.yml and Dockerfile use Python 3.11 with conda-forge builds of the same library versions, because conda-forge has no Python 3.12 build of scikit-learn 1.2.2. Tests pass in the container; numeric results were not regenerated there.