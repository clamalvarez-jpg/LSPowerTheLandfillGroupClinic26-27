# LS Power & The Landfill Group: HMC Clinic 2026–27

Code, data notes and results for the 2026–27 HMC Clinic project with LS Power and The Landfill Group.
The project models landfill-gas production and collection at individual wells, using South Wake Landfill
monitoring data. Each folder matches a section of the Midyear Report, so a reader can go from a section
of the report to the work behind it.

## Folders

| Folder | Report section | What it contains |
|---|---|---|
| `sec_1_introduction/` | I. Introduction | Project context, problem statement and deliverables; site photos and figures used in the introduction. |
| `sec_2_project_background/` | II. Project Background | Project definition, objectives, functions and constraints; supporting diagrams. |
| `sec_3_literature_review/` | III. Literature Review | Papers, notes and summaries of key inputs, outputs and equations (e.g. LandGEM, Ridge/LASSO, GCAR). |
| `sec_4_data_analysis/` | IV. Data Analysis | Data overview, notes from the site visit, the Excel spreadsheet, SQL database build and merges, early linear regression, and exploratory data analysis. |
| `sec_5_prototyping/` | V. Prototyping the Model | Baseline methane-generation spreadsheet, Ridge/LASSO models, GCAR gap filling and forecasting, and a notebook that reproduces the Section V results. |
| `sec_6_final_fall_model/` | VI. Final Fall Semester Model | The final fall model (well flow from vacuum and related inputs): development, results and interpretation. |
| `sec_7_system_impact/` | VII. System Impact | Material on the model's wider operational, environmental and economic impact. |
| `sec_8_project_management/` | VIII. Project & Team Management | Fall and spring goals, deliverables, schedules and team organisation. |
| `references/` | IX. References | Full reference list and any freely shareable PDFs. |
| `docs/` | — | Midyear Report and other write-ups, presentations, and setup guides. |

## Inside a section folder

Use these subfolders where they apply; not every section needs all of them.

- `notebooks/`: Jupyter notebooks, saved with outputs so results show on GitHub.
- `src/`: reusable Python scripts and functions.
- `figures/`: plots and images used in the report.
- `results/`: tables and other outputs (CSV, Excel).
- `data/`: a README saying which data files go there. Client data files themselves are not committed.
- `README.md`: a short summary of the folder and which report figures or numbers come from where.

## Data

The monitoring data belong to LS Power / The Landfill Group and are not stored in this repository.
Ask the clinic team for the data files, and add them to a folder's `data/` only to re-run code locally.
