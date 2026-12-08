# When do the blasts after 2021-12-17 start? Used to pick the outcome window W (must end before the next blast).
# Needs events (sql/01) and blasts (sql/04). Packages: DBI, duckdb. Run from the repo root.
library(DBI); library(duckdb)
drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE); con <- DBI::dbConnect(drv)
bs <- DBI::dbGetQuery(con, "select epoch(burst_start) as s from blasts where blast_id = '2021-12-17'")$s
m <- DBI::dbGetQuery(con, sprintf("
  select cast(floor(epoch(event_timestamp) / 60) as bigint) as m, count(distinct account_id) as n,
         min(epoch(event_timestamp)) as s0
  from events
  where event_name = 'promotion_created' and epoch(event_timestamp) between %f and %f
  group by 1 having count(distinct account_id) >= 1000 order by 1", bs, bs + 120 * 86400))
m$days_after_1217_burst <- round((m$s0 - bs) / 86400, 2)
m$utc_time <- format(as.POSIXct(m$s0, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d %H:%M UTC")
cat("Minutes with >= 1000 promo recipients in the 120 days after the 12-17 burst:\n")
print(m[, c("utc_time", "days_after_1217_burst", "n")], row.names = FALSE)
later <- m[m$days_after_1217_burst > 1, ]   # the first rows are the 12-17 burst itself
cat("\nNext mass blast starts", later$days_after_1217_burst[1], "days after the 12-17 burst start (", later$utc_time[1], ") -> W must be below this.\n")
DBI::dbDisconnect(con, shutdown = TRUE)
