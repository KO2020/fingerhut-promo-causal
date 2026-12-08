# Fingerhut promo causal analysis (STAT 420 final project)

Does sending a promotion raise the chance that an account's first order ships?

## Layout

| Folder / file | What it is |
|---|---|
| `sql/` | Builds `project.duckdb` from the raw data (run in numeric order; see `sql/README.md`) |
| `R/` | Analysis: blast exploration, DAG, CI tests, success window, overlap, outcome checks (see `R/README.md`) |
| `figures/` | Figures written by the R scripts |
| `draft.qmd` | Final report (Quarto, R chunks) |
| `exploration/` | Early exploratory work (Python notebook + notes) that shaped the analysis (see `exploration/README.md`) |

## Reproducing

1. Put the Fingerhut export at `Fingerhut Data/export.csv` (not included; gitignored).
2. Build the database by running `sql/01`–`06` in order (`sql/README.md` has a loop for R or Python).
3. Run the scripts in `R/` in numeric order from the repo root.
4. Render the report: `quarto render draft.qmd`.

Only one process can write to `project.duckdb` at a time. Close notebook kernels and R sessions
that have it open before rebuilding or rendering.

## Conventions

**All dates and "days" are UTC.** Timestamps are converted with epoch arithmetic, e.g.

```sql
date '1970-01-01' + cast(floor(epoch(event_timestamp) / 86400) as integer)  -- UTC date
```

Do not use `cast(event_timestamp as date)` or `::date`: on a `TIMESTAMP WITH TIME ZONE` that uses
the machine's local time zone, so results differ between computers. 

## Requirements

- R with: DBI, duckdb, dplyr, ggplot2, scales, dagitty, ggdag, rpart, rpart.plot, mgcv, knitr, rmarkdown
- Quarto
- Python (`requirements.txt`) only for the notebook in `exploration/`
