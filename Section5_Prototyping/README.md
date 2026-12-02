# LS Power & The Landfill Group: HMC Clinic 2026–27, Section V Prototyping

This repository holds the code and results behind **Section V, "Prototyping the Model"**, of the
2026–27 Midyear Report. The models are trained and tested on South Wake Landfill well-monitoring data.

**Start here: [`notebooks/Section5_Prototyping.ipynb`](notebooks/Section5_Prototyping.ipynb).**
GitHub shows it with all outputs and figures already run, so nothing needs to be installed to read
the results.

## Where each Section V result comes from

| Report item | Value in report | Notebook cell | Saved output |
|---|---|---|---|
| §5.2.2 λ for Ridge / LASSO (gas-flow model) | 376.9 / 0.027 | 5.2.2-A | `results/section5_2_2_flow_ridge_lasso.csv` |
| §5.2.2 MAE: single predictor / Ridge / LASSO | 4.95 / 4.57 / 4.52 scfm CH₄ | 5.2.2-B | `results/section5_2_2_methane_mae.csv` |
| §5.2.3 Figure 13: GCAR vs. historical CH₄ (173 wells) | — | 5.2.3-A | `figures/figure13_gcar_vs_historical_ch4.png` |
| §5.2.3 GCAR gap filling | — | 5.2.3-B | `data/South_Wake_Landfill_filled.db`, `results/gcar_imputation_holdout.csv` |
| §5.2.3 GCAR combined with Ridge / LASSO | — | 5.2.3-C | `results/section5_2_3_gcar_ridge_lasso_backtest.csv`, `figures/sec7_backtest.png` |
| §5.2.3 Figure 14: well mean vs. Ridge (3 / 6 inputs) | 10.82 / 9.66 / 9.53 MAE | not in this repo | — |
| §5.1.1 Missing-data and data-quality checks | — | — | `results/South_Wake_Landfill_data_quality.xlsx` |

The single predictor in §5.2.2 is each well's historical median methane flow, used directly as the
prediction with no regression fitted. The λ values in §5.2.2 belong to the gas-flow models (5.2.2-A),
not to the methane models whose MAEs are quoted. The methane models chose λ = 651 (Ridge) and 0.137
(LASSO); both are printed in cell 5.2.2-B.

## Folder layout

```
notebooks/
  Section5_Prototyping.ipynb      # Section V results, mapped to the report (start here)
  landfill_forecasting_full.ipynb # the team's full working notebook (Sections 0–7)
src/
  gcar_prototype.py               # Gaussian-copula autoregressive (GCAR) model
  impute_gcar.py                  # fills missing database entries with GCAR -> South_Wake_Landfill_filled.db
  holdout_test.py                 # accuracy test of the gap filling
data/                             # databases go here to re-run (see data/README.md; not included)
figures/                          # figures written by the notebooks
results/                          # tables written by the notebooks and scripts
docs/references.md                # literature behind Ridge, LASSO and GCAR
```

## Re-running

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
cd notebooks
jupyter nbconvert --to notebook --execute Section5_Prototyping.ipynb --inplace   # about 2 minutes
```

You need the databases in `data/` to re-run (see `data/README.md`). To rebuild the gap-filled database
and the hold-out test from scratch:

```bash
cd src
python impute_gcar.py ../data/South_Wake_Landfill.db ../data/South_Wake_Landfill_filled.db
python holdout_test.py ../data/South_Wake_Landfill.db ../results/gcar_imputation_holdout.csv
```

The GCAR steps use fixed random seeds, so re-runs reproduce the tables. Figure 13 is one random draw
per well: individual points vary from run to run, but the distribution does not.

## Data

The monitoring data belong to LS Power / The Landfill Group, so the databases are not in this
repository. Only add them if the liaisons approve sharing the data at this repository's visibility.
The notebooks already contain every output, so readers can see the results without the data.
