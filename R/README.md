# R scripts

Run from the repo root. `project.duckdb` must already contain the tables built by `sql/01`–`sql/06` (see `sql/README.md`).
Packages: DBI, duckdb, dplyr, ggplot2, scales, dagitty, ggdag, rpart, rpart.plot, mgcv, splines (base).


| Script | What it does | Writes |
|---|---|---|
| `01_explore_blast.R` | Blast timing, who got the 12-17 promo, cohort flow (plots) | `figures/01–06` |
| `02_dag.R` | DAG, minimal adjustment set, implied independences | `figures/07_dag.png`, `results/dag_statements.csv` |
| `03_tree.R` | Decision tree: who got the 12-17 blast | `figures/08_*` |
| `04_ci_tests.R` | Tests the DAG's independence statements among pre-blast variables (needs `02` first) | `results/04_ci_tests.csv` |
| `05_success_window.R` | How long after a blast do accounts ship (earlier blasts 11-12, 10-08) | `figures/09_*`, `results/05_*` |
| `06_overlap.R` | Propensity model, overlap, weights, weighted-means table | `figures/10_*`, `results/06_*` |
| `07_outcome_checks.R` | Outcome windows, contamination, Channel -> Y check, ActPost statements | `results/07_*` |
| `08_next_blast.R` | Start times of the mass blasts after 12-17 (limits the outcome window) | prints only |

`results/*.csv` is not committed (`*.csv` is in `.gitignore`); rerun the scripts to regenerate.

## Specification switch (v2 = Mailed -> Y)

`R/02`, `R/04`, `R/06` and `R/07` run the **main** specification by default (Mailed is NOT in the adjustment set). To run the
**v2 sensitivity specification** (same DAG plus Mailed -> Y, so Mailed IS in the adjustment set), set `SPEC` first:

```r
SPEC <- "mailed"
source("R/02_dag.R"); source("R/04_ci_tests.R"); source("R/06_overlap.R"); source("R/07_outcome_checks.R")
rm(SPEC)   # back to the main specification
```

v2 outputs carry a `_v2` suffix (`figures/07_dag_v2.png`, `figures/10_overlap_v2.png`, `results/dag_statements_v2.csv`, `results/04_ci_tests_v2.csv`, ...), so main results are not overwritten. Run `R/02` before `R/04` within the same spec.
