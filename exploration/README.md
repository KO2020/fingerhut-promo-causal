# Exploration

Early exploratory work that shaped the analysis design. The final pipeline is in `sql/` and `R/`.

| File | Contents |
|---|---|
| `01_initial_exploration.ipynb` | Event order, pre-intervention promo assignment, repeat promos, time from approval to shipping |
| `notes.md` | Working notes |

## Findings and where they led

| Finding | Led to |
|---|---|
| Promos go out in mass blasts that target a window of days since approval | Blast-cohort design (`sql/04_blasts.sql`, `sql/05_blast_cohort.sql`) |
| The 12-17-2021 blast reached about 61% of its window, and the next blast is 44 days later | Main cohort and the 45-day success window (`R/05`, `R/08`) |
| Accounts get promos on a median of 4 separate days | Prior promo history as a confounder |
| Each account's record ends at its first shipped order | Outcome is first shipment; post-shipment promos cannot be studied |
| Median time from approval to shipping is 13-16 days, among accounts that ship | Fixed success window instead of IPCW |

## How to run

Python notebook (`requirements.txt`). Needs `project.duckdb` built from `sql/01`-`06`. Outputs are saved in the notebook.
