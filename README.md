# ADMET prediction and CDK4 series profiling

Solubility, hERG and CYP3A4 models trained on public TDC data, evaluated with scaffold splits against a MW + logP baseline, then applied to 1,909 curated CDK4 compounds (project 3) with applicability-domain confidence tiers.

**Key results** (full detail in [report.md](report.md))

| Endpoint | Chosen model | Scaffold-split performance | Baseline (MW + logP) |
|---|---|---|---|
| Solubility | HistGradientBoosting | RMSE 1.05, R² 0.81 | RMSE 1.53, R² 0.61 |
| hERG | Random forest | AUROC 0.865 | AUROC 0.751 |
| CYP3A4 | HistGradientBoosting | AUROC 0.910 | AUROC 0.752 |

The CDK4 series sits further from the training data than the scaffold-split test sets (median max Tanimoto 0.23 to 0.31 vs 0.39 to 0.48), so these numbers do not transfer to it. Predictions are used as within-series rankings only and are not experimentally validated.

## Run

```bash
conda env create -f environment.yml && conda activate chem-admet
python -m admet.standardize                # cleans 3 datasets -> data/clean_*.csv, out/drop_log.csv
python -m admet.baseline herg              # also: solubility, cyp3a4
python -m admet.domain herg                # also: solubility, cyp3a4
python -m admet.profile <cdk4.csv> <smiles-column>
python admet/summarize.py                  # run from repo root
python -m pytest
```

Docker: `docker build -t admet . && docker run --rm admet` (runs the tests).

## Layout

- `admet/load.py`: TDC loading and data inspection
- `admet/standardize.py`: cleaning, filters, deduplication, drop log
- `admet/split.py`, `admet/features.py`: scaffold split, Morgan + RDKit descriptors
- `admet/baseline.py`: RF, HGB and MW+logP baseline across seeds
- `admet/domain.py`: applicability-domain analysis
- `admet/profile.py`, `admet/summarize.py`: CDK4 predictions, percentiles, shortlist
- `out/`: results (drop log, run tables, CDK4 profile, shortlist)
- `tests/`: unit tests

## Limitations
See [report.md](report.md#limitations).

## License

Code: MIT.
