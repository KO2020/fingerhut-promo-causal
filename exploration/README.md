# Exploration

<!-- 1–2 sentences: this folder holds the early exploratory work that shaped the final
     analysis. It is kept for transparency; the final pipeline lives in `sql/` and `R/`. -->

## Files

| File | What it is |
|---|---|
| `01_initial_exploration.ipynb` | <!-- one line: what the notebook covers --> |
| `notes.md` | <!-- one line: working notes / draft ideas --> |

## Questions explored

<!-- The questions you started with, e.g.
1. How were promos assigned before the intervention?
2. What does a typical account journey look like (order and number of steps)?
3. ... -->

## Key findings and where they led

<!-- The most important section: connect each finding to the final analysis.
     Format: finding → what it became (file or report section). -->

| Finding | Led to |
|---|---|
| <!-- e.g. promos go out in mass "blasts" on specific days --> | <!-- e.g. blast-cohort design, `sql/04_blasts.sql`, `sql/05_blast_cohort.sql` --> |
| <!-- e.g. typical order of events in an account's journey --> | <!-- e.g. DAG edges, `R/02_dag.R` --> |
| | |

## Dead ends / what didn't work

<!-- Approaches you tried and dropped, and why. Shows judgment and saves others time. -->

## How to run

<!-- Python notebook (uses `.venv` / `requirements.txt`). Needs `project.duckdb`
     built from `sql/01`–`06` (see `sql/README.md`). Note: the notebook also creates
     some scratch tables of its own (e.g. `first_events`). Outputs are saved in the
     notebook, so it does not need to be rerun to be read. -->
