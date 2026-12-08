# Is the last catalog mailing before the 12-17 burst part of the same campaign as the blast?
# For each in-window account: days from its last catalog mailing (two event types) to the burst start,
# how that differs between treated and control, and on which days the mailings went out.
# If mailings come in batches right before the burst, or if treated accounts were mailed very differently,
# the mailing is part of the campaign (still pre-treatment, so safe to adjust for, but say so in the report).
# Needs blast_features, blasts, events. Packages: DBI, duckdb. Run from the repo root.

library(DBI); library(duckdb)
drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE); con <- DBI::dbConnect(drv)

mail_types <- c("catalog_(mail)", "catalog_(email)_(experian)")
for (ev in mail_types) {
  d <- DBI::dbGetQuery(con, sprintf("
    with c as (select f.account_id, f.treated, epoch(b.burst_start) as bs
               from blast_features f join blasts b on b.blast_id = f.blast_id
               where f.blast_id = '2021-12-17'),
    m as (select c.account_id, max(epoch(e.event_timestamp)) as t_last, count(*) as n_mail
          from c join events e on e.account_id = c.account_id and e.event_name = '%s'
               and epoch(e.event_timestamp) < c.bs
          group by 1)
    select c.treated, (c.bs - m.t_last) / 86400.0 as d_last_mail, coalesce(m.n_mail, 0) as n_mail
    from c left join m on m.account_id = c.account_id", ev))
  cat("\n=====", ev, "=====\n")
  cat("accounts:", nrow(d), " ever mailed before the burst:", round(100 * mean(!is.na(d$d_last_mail)), 1), "%\n")
  cat("Days from the last mailing to the burst (accounts mailed at least once), by group:\n")
  print(round(rbind(treated = quantile(d$d_last_mail[d$treated & !is.na(d$d_last_mail)], c(0, .1, .25, .5, .75, .9, 1)),
                    control = quantile(d$d_last_mail[!d$treated & !is.na(d$d_last_mail)], c(0, .1, .25, .5, .75, .9, 1))), 1))
  bins <- cut(d$d_last_mail, c(-Inf, 1, 3, 7, 14, 30, 60, Inf), labels = c("<1d", "1-3d", "3-7d", "7-14d", "14-30d", "30-60d", "60d+"))
  bins <- addNA(bins); levels(bins)[is.na(levels(bins))] <- "never"
  t1 <- table(bins, d$treated)
  cat("Share of accounts that got the blast, by time since the last mailing:\n")
  print(data.frame(last_mail = rownames(t1), accounts = rowSums(t1), pct_treated = round(100 * t1[, 2] / rowSums(t1), 1)), row.names = FALSE)

  # which days did the mailings go out? (mailings per UTC day, 45 days before the burst)
  days <- DBI::dbGetQuery(con, sprintf("
    with c as (select f.account_id, epoch(b.burst_start) as bs
               from blast_features f join blasts b on b.blast_id = f.blast_id where f.blast_id = '2021-12-17')
    select floor((c.bs - epoch(e.event_timestamp)) / 86400.0) as days_before, count(distinct c.account_id) as accounts
    from c join events e on e.account_id = c.account_id and e.event_name = '%s'
         and epoch(e.event_timestamp) < c.bs and epoch(e.event_timestamp) >= c.bs - 45 * 86400
    group by 1 order by 1", ev))
  cat("Accounts mailed, by day before the burst (0 = the 24 hours before the burst):\n")
  print(days, row.names = FALSE)
}
DBI::dbDisconnect(con, shutdown = TRUE)
