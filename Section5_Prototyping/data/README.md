# Data

Put the following files in this folder to re-run the notebooks. They are not included in the
repository because the data belong to LS Power / The Landfill Group (they are also listed in
`.gitignore`). Team members can get them from the project's shared drive or the clinic team.

| File | Used by | Contents |
|---|---|---|
| `South_Wake_Landfill.db` | `Section5_Prototyping.ipynb`, `src/impute_gcar.py`, `src/holdout_test.py` | Original South Wake monitoring, liquid-level, as-built and tonnage tables (unaltered) |
| `South_Wake_Landfill_filled.db` | `Section5_Prototyping.ipynb`, full notebook Section 7 | Same data with missing monitoring entries filled by GCAR. Every filled cell is listed in the `imputation_log` table |
| `Landfill_Project_Data.db` | `landfill_forecasting_full.ipynb`, Sections 1–6 | Team project database (`raw_south_wake_*_v3` tables) |
