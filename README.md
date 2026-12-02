# LS Power & The Landfill Group: HMC Clinic 2026–27

Code for the 2026–27 HMC Clinic project with LS Power and The Landfill Group, which models landfill-gas
flow at individual wells using South Wake Landfill monitoring data. Each folder holds the code behind
one section of the Midyear Report.

## Folders

| Folder | Report section | What it contains |
|---|---|---|
| `sec_4_data_analysis/` | IV. Data Analysis | Building the database from the provided spreadsheets (SQL tables and merges), the first linear regression, and exploratory data analysis. |
| `sec_5_prototyping/` | V. Prototyping the Model | The baseline methane-generation spreadsheet, Ridge and LASSO regression, and GCAR models for filling gaps and forecasting. |
| `sec_6_final_fall_model/` | VI. Final Fall Semester Model | The final fall model, which predicts individual well flow from vacuum and related inputs, with its results. |

Each folder has its own `README.md` saying which report figures and numbers come from which notebook or script.

## Data

The monitoring data belong to LS Power / The Landfill Group and are not stored in this repository.
Ask the clinic team for the data files, and add them to a folder's `data/` only to re-run code locally.
