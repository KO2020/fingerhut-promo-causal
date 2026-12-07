# Success window W: how long after a reference moment do accounts that ship actually ship?
# Uses only data BEFORE the 2021-12-17 blast. Two reference moments:
#   (1) the previous blast, 2021-11-12  (main)
#   (2) the blast of 2021-10-08  (secondary check)
# At each reference moment we take the same kind of accounts as in the 12-17 cohort (approved, no order, not
# shipped, 17-81 days since approval) and look at the time from that moment to `order_shipped`.
# Needs acct_state and events (sql/01-02). Run from the repo root. Packages: DBI, duckdb, ggplot2.

library(DBI)
library(duckdb)
library(ggplot2)

H     <- 120     # follow-up length in days (only shipments within H days of the reference moment count here)
MIN_D <- 17      # same days-since-approval window as the 12-17 cohort
MAX_D <- 81
Q     <- 0.75    # candidate rule: W = day by which Q of the shipments (within H days) have happened

drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE)
con <- DBI::dbConnect(drv)
sec <- function(x) as.numeric(as.POSIXct(x, tz = "UTC"))                 # seconds since 1970, UTC
fill <- function(s, ...) {                                               # replace {NAME} placeholders in SQL text
  a <- list(...)
  for (n in names(a)) s <- gsub(paste0("{", n, "}"), format(a[[n]], nsmall = 3, scientific = FALSE, trim = TRUE), s, fixed = TRUE)
  s
}

# ---- 1. Order -> ship lag (a lower bound for W) -------------------------------------------------------
lag <- DBI::dbGetQuery(con, "select (epoch(t_ship) - epoch(t_order)) / 86400.0 as days
                             from acct_state where t_order is not null and t_ship is not null")
cat("\n== Days from first order to shipment (accounts with both) ==\n")
cat("accounts:", nrow(lag), "  shipped before the order event:", sum(lag$days < 0), "\n")
print(round(quantile(lag$days[lag$days >= 0], c(.1, .25, .5, .75, .9, .95, .99)), 1))

# ---- 2. Find the burst of a blast day, and a quiet day ------------------------------------------------
find_burst <- function(day) {   # minutes with >= 50 distinct promo recipients, contiguous around the day's peak
  m <- DBI::dbGetQuery(con, fill("
    select cast(floor(epoch(event_timestamp) / 60) as bigint) as m, count(distinct account_id) as n,
           min(epoch(event_timestamp)) as s0, max(epoch(event_timestamp)) as s1
    from events
    where event_name = 'promotion_created' and epoch(event_timestamp) between {LO} and {HI}
    group by 1 order by 1", LO = sec(day) - 86400, HI = sec(day) + 2 * 86400))
  big <- m[m$n >= 50, ]
  peak <- big$m[which.max(big$n)]
  grp <- cumsum(c(1, diff(big$m) != 1)); g <- grp[big$m == peak]
  blk <- big[grp == g, ]
  c(start = min(blk$s0), end = max(blk$s1), minutes = nrow(blk), accounts_peak_minute = max(blk$n))
}
# ---- 3. Eligible accounts at a reference moment, and when they ship -------------------------------------
get_cohort <- function(ref, burst_end) {
  DBI::dbGetQuery(con, fill("
    with pm as (
      select account_id, epoch(event_timestamp) as s
      from events
      where event_name = 'promotion_created' and epoch(event_timestamp) between {REF} and {END}),
    trt as (select distinct account_id from pm)
    select a.account_id,
           ({REF} - epoch(a.t_appr)) / 86400.0 as days_since_appr,
           (epoch(a.t_ship) - {REF}) / 86400.0 as t_ship_days,
           (t.account_id is not null) as treated_burst
    from acct_state a
    left join trt t on t.account_id = a.account_id
    where epoch(a.t_appr) < {REF}
      and (a.t_order is null or epoch(a.t_order) >= {REF})
      and (a.t_ship  is null or epoch(a.t_ship)  >= {REF})
      and ({REF} - epoch(a.t_appr)) / 86400.0 between {MIN} and {MAX}",
    REF = ref, END = burst_end, MIN = MIN_D, MAX = MAX_D))
}

refs <- list("previous blast (2021-11-12)"  = find_burst("2021-11-12"),
             "secondary check (2021-10-08)" = find_burst("2021-10-08"))
for (nm in names(refs)) {
  b <- refs[[nm]]
  cat("\n==", nm, "==\n")
  cat("burst start:", format(as.POSIXct(b["start"], origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d %H:%M:%OS3 UTC"),
      "\nburst end:  ", format(as.POSIXct(b["end"], origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d %H:%M:%OS3 UTC"),
      "\nminutes in burst:", b["minutes"], "  accounts in the busiest minute:", b["accounts_peak_minute"], "\n")
}
cohorts <- lapply(refs, function(b) get_cohort(b["start"], b["end"]))
DBI::dbDisconnect(con, shutdown = TRUE)

# ---- 4. Summaries ------------------------------------------------------------------------------------------
# "received the blast" = got a promo inside the burst; "did not" = eligible but no promo in the burst.
# These groups were chosen by the blast list, so compare them only to see the SHAPE of the timing, not the effect.
all_v <- do.call(c, lapply(names(cohorts), function(nm) {
  df <- cohorts[[nm]]
  v <- list(`everyone eligible` = df,
            `received the blast` = df[df$treated_burst, ],
            `did not receive the blast` = df[!df$treated_burst, ])
  mapply(function(d, vn) { d$reference <- nm; d$variant <- vn; d }, v, names(v), SIMPLIFY = FALSE)
}))
summ <- do.call(rbind, lapply(all_v, function(d) {
  ship <- !is.na(d$t_ship_days) & d$t_ship_days <= H
  q <- quantile(d$t_ship_days[ship], c(.5, Q, .9))
  data.frame(reference = d$reference[1], group = d$variant[1], accounts = nrow(d), shipped_within_H = sum(ship),
             pct_shipped_by_30 = round(100 * mean(!is.na(d$t_ship_days) & d$t_ship_days <= 30), 2),
             pct_shipped_by_60 = round(100 * mean(!is.na(d$t_ship_days) & d$t_ship_days <= 60), 2),
             pct_shipped_by_H  = round(100 * mean(ship), 2),
             day_50pct = round(q[1], 1), day_Qpct = round(q[2], 1), day_90pct = round(q[3], 1), row.names = NULL)
}))
cat("\n== Time from the reference moment to shipment (among accounts shipped within", H, "days) ==\n")
cat("day_50pct / day_Qpct (Q =", Q, ") / day_90pct = day by which that share of those shipments has happened\n")
print(summ, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(summ, "results/05_success_window.csv", row.names = FALSE)

# ---- 5. Curves: share of the eligible accounts shipped by day t ---------------------------------------------
grid <- 0:H
curves <- do.call(rbind, lapply(all_v, function(d)
  data.frame(day = grid, pct_shipped = sapply(grid, function(t) 100 * mean(!is.na(d$t_ship_days) & d$t_ship_days <= t)),
             reference = d$reference[1], variant = d$variant[1])))
p <- ggplot(curves, aes(day, pct_shipped, color = variant)) +
  geom_line(linewidth = 0.9) + facet_wrap(~reference) +
  geom_vline(xintercept = c(30, 60), linetype = "dotted", color = "grey50") +
  scale_x_continuous(breaks = seq(0, H, 15)) +
  labs(x = "Days after the blast moment", y = "% of eligible accounts shipped by then", color = NULL,
       title = "How quickly do eligible accounts ship after a blast?") +
  theme_minimal() + theme(legend.position = "bottom")
print(p)
ggsave("figures/09_success_window.png", p, width = 10, height = 5, dpi = 150, bg = "white")
