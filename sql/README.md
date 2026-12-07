# SQL: building project.duckdb

Run the files in numeric order, from the repo root, against `project.duckdb`
(created automatically on first connect; it is gitignored). The raw CSV must be at
`Fingerhut Data/export.csv` (also gitignored).

| File | Creates | Depends on |
|---|---|---|
| `01_events.sql` | `events` (raw event log) | the CSV |
| `02_acct_state.sql` | `acct_state` (one row per approved account) | `events` |
| `03_promo_days.sql` | `promo_days` (account × promo day) | `events` |
| `04_blasts.sql` | `blasts` (one row per mass blast: burst start/end, days-since-approval window) | none |
| `05_blast_cohort.sql` | `blast_cohort` (eligible accounts × blast; `treated`, `in_window`) | `acct_state`, `events`, `blasts` |
| `06_blast_features.sql` | `blast_features` (in-window accounts × pre-burst features: promo history, recency, event counts, prior declines) | `blast_cohort`, `blasts`, `events` |

Python:
```python
import duckdb, pathlib
con = duckdb.connect("project.duckdb")
for f in sorted(pathlib.Path("sql").glob("*.sql")):
    con.execute(f.read_text())
```

R:
```r
library(DBI); library(duckdb)
con <- dbConnect(duckdb(), dbdir = "project.duckdb")
for (f in sort(list.files("sql", pattern = "\\.sql$", full.names = TRUE)))
  dbExecute(con, paste(readLines(f), collapse = "\n"))
dbDisconnect(con, shutdown = TRUE)
```
Only one process can write to the database at a time; afterwards open it with
`read_only = TRUE` (R) / `read_only=True` (Python), and close notebook kernels first.

## Conventions

**All dates and "days" are UTC.** Timestamps are converted with epoch arithmetic, e.g.

```sql
date '1970-01-01' + cast(floor(epoch(event_timestamp) / 86400) as integer)  -- UTC date
```

Do not use `cast(event_timestamp as date)` or `::date`: on a `TIMESTAMP WITH TIME ZONE` that uses
the machine's local time zone, so results differ between computers. It also fails in R's duckdb,
which lacks the time-zone (ICU) extension. Epoch arithmetic needs no extension and gives the same
answer everywhere.
