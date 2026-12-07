# Explore the 2021-12-17 mass blast: timing, who got included, and balance.
# Run from the repo root, after sql/01-05 have been built into project.duckdb
# (see sql/README.md). Needs: DBI, duckdb, dplyr, ggplot2, scales.

library(DBI)
library(duckdb)
library(dplyr)
library(ggplot2)
library(scales)

stopifnot(file.exists("project.duckdb"))
con <- dbConnect(duckdb(), dbdir = "project.duckdb", read_only = TRUE)
# Close any Python/Jupyter session using the database first (only one writer, and
# a read-only open fails if another process has it open for writing).

blast <- "2021-12-17"
b <- dbGetQuery(con, sprintf("select * from blasts where blast_id = '%s'", blast))
win <- c(b$min_days, b$max_days)
dir.create("figures", showWarnings = FALSE)

theme_set(theme_minimal(base_size = 12))
treat_cols <- c(`Got blast promo` = "#1b6ca8", `No promo (control)` = "#9a9a9a")

# ---- 1. Burst timing: promo-receiving accounts per minute around the burst ------
timing <- dbGetQuery(con, sprintf("
  select floor(epoch(e.event_timestamp) / 60) * 60 as minute_epoch,
         count(distinct e.account_id) as accounts
  from events e, blasts b
  where b.blast_id = '%s'
    and e.event_name = 'promotion_created'
    and epoch(e.event_timestamp) between epoch(b.burst_start) - 1800
                                     and epoch(b.burst_end)   + 1800
  group by 1 order by 1", blast))
# epoch seconds -> UTC date-time (avoids needing DuckDB's time-zone extension)
timing$minute <- as.POSIXct(timing$minute_epoch, origin = "1970-01-01", tz = "UTC")

p1 <- ggplot(timing, aes(minute, accounts)) +
  geom_col(fill = "#1b6ca8") +
  scale_y_continuous(labels = comma) +
  labs(title = "Promotions sent per minute around the 2021-12-17 blast",
       subtitle = "Burst lasts about 8 minutes; outside it, about 2 accounts per minute",
       x = "Time (UTC)", y = "Accounts receiving a promo")
ggsave("figures/01_burst_timing.png", p1, width = 8, height = 4.5, dpi = 150)

# ---- 2. Inclusion rate by days since approval (all eligible accounts) ----------
# Shows the targeting edges and the analysis window (shaded).
inc <- dbGetQuery(con, sprintf("
  select floor(days_since_appr * 2) / 2 as days_bin,
         count(*) as n, avg(treated::int) as share_treated
  from blast_cohort
  where blast_id = '%s' and days_since_appr between 5 and 120
  group by 1 order by 1", blast))

p2 <- ggplot(inc, aes(days_bin, share_treated)) +
  annotate("rect", xmin = win[1], xmax = win[2], ymin = -Inf, ymax = Inf,
           fill = "#1b6ca8", alpha = 0.10) +
  geom_line(color = "#1b6ca8") +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  labs(title = "Share of eligible accounts that got the blast promo, by days since approval",
       subtitle = sprintf("Half-day bins. Shaded = analysis window (%g to %g days)", win[1], win[2]),
       x = "Days since approval at burst start", y = "Share who got the promo")
ggsave("figures/02_inclusion_by_days.png", p2, width = 8, height = 4.5, dpi = 150)

# Same picture with sample size, to see where the counts are thin.
# Bars alternate tall/short because each bar is half a day: accounts approved 0-12 h
# before the burst's clock time (about 4:25 am-4:25 pm Pacific, busy approval hours)
# vs 12-24 h before it (about 4:25 pm-4:25 am Pacific, quiet hours).
inc <- inc |>
  mutate(half_of_day = factor(ifelse(days_bin %% 1 == 0,
           "0-12 h before burst clock time (approved ~4:25 am-4:25 pm PT)",
           "12-24 h before burst clock time (approved ~4:25 pm-4:25 am PT)"),
         levels = c("0-12 h before burst clock time (approved ~4:25 am-4:25 pm PT)",
                    "12-24 h before burst clock time (approved ~4:25 pm-4:25 am PT)")))

p2b <- ggplot(inc, aes(days_bin, n, fill = half_of_day)) +
  annotate("rect", xmin = win[1], xmax = win[2], ymin = -Inf, ymax = Inf,
           fill = "#1b6ca8", alpha = 0.10) +
  geom_col() +
  annotate("text", x = 21.5, y = 2350, label = "~21 days = Nov 26, 2021\n(Black Friday approvals)",
           hjust = 0, size = 3) +
  scale_fill_manual(values = c("#6b6b6b", "#bdbdbd"), name = "Bar = half a day of approvals") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Eligible accounts per half-day bin",
       subtitle = sprintf("Blue band = analysis window (%g to %g days)", win[1], win[2]),
       x = "Days since approval at burst start", y = "Accounts") +
  theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/02b_eligible_counts.png", p2b, width = 8, height = 4.8, dpi = 150)

# ---- 3. Balance inside the window: days since approval, treated vs control -----
coh <- dbGetQuery(con, sprintf("
  select account_id, appr_channel, had_prior_promo, days_since_appr, treated
  from blast_cohort where blast_id = '%s' and in_window", blast)) |>
  mutate(group = factor(ifelse(treated, "Got blast promo", "No promo (control)"),
                        levels = names(treat_cols)))

p3 <- ggplot(coh, aes(days_since_appr, fill = group)) +
  geom_histogram(binwidth = 2, position = "identity", alpha = 0.55) +
  scale_fill_manual(values = treat_cols, name = NULL) +
  scale_y_continuous(labels = comma) +
  labs(title = "Days since approval: treated vs control (inside the window)",
       x = "Days since approval at burst start", y = "Accounts")
ggsave("figures/03_days_since_approval_balance.png", p3, width = 8, height = 4.5, dpi = 150)

# ---- 4. Balance on channel and prior promo --------------------------------------
cat_summary <- coh |>
  mutate(prior_promo = ifelse(had_prior_promo, "Prior promo", "No prior promo")) |>
  group_by(appr_channel, prior_promo) |>
  summarise(n = n(), share_treated = mean(treated), .groups = "drop")
print(cat_summary)

p4 <- ggplot(cat_summary, aes(prior_promo, share_treated, fill = appr_channel)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = comma(n)), position = position_dodge(width = 0.8),
            vjust = -0.4, size = 3.2) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_fill_manual(values = c(web = "#1b6ca8", phone = "#e08a1e"), name = "Approval channel") +
  labs(title = "Share who got the blast promo, by approval channel and prior promo",
       subtitle = "Labels = accounts in each group (inside the window)",
       x = NULL, y = "Share who got the promo")
ggsave("figures/04_balance_channel_prior.png", p4, width = 8, height = 4.5, dpi = 150)

# ---- 5. Quick numbers -----------------------------------------------------------
coh |>
  group_by(group) |>
  summarise(n = n(), mean_days = mean(days_since_appr),
            pct_web = mean(appr_channel == "web"),
            pct_prior_promo = mean(had_prior_promo)) |>
  print()

# ---- 6. Split tree: full dataset -> analysis dataset (by account_id) --------------
# `flow` has one row per path an account can take through the splits (with its count).
flow <- dbGetQuery(con, sprintf("
  with b as (select * from blasts where blast_id = '%s'),
  all_acc as (select distinct account_id from events)
  select
    case when a.account_id is null           then 'Never approved'
         when a.t_appr >= b.burst_start      then 'Approved after blast'
         else 'Approved before blast' end                       as s1,
    case when a.account_id is null           then 'Never approved'
         when a.t_appr >= b.burst_start      then 'Approved after blast'
         when c.account_id is null           then 'Already ordered or shipped'
         else 'Eligible (no order yet)' end                     as s2,
    case when a.account_id is null           then 'Never approved'
         when a.t_appr >= b.burst_start      then 'Approved after blast'
         when c.account_id is null           then 'Already ordered or shipped'
         when c.in_window                    then 'In window'
         when c.days_since_appr < b.min_days then 'Too new (below window)'
         else 'Too old (above window)' end                      as s3,
    case when a.account_id is null           then 'Never approved'
         when a.t_appr >= b.burst_start      then 'Approved after blast'
         when c.account_id is null           then 'Already ordered or shipped'
         when c.in_window and c.treated      then 'Treated'
         when c.in_window                    then 'Control'
         when c.days_since_appr < b.min_days then 'Too new (below window)'
         else 'Too old (above window)' end                      as s4,
    count(*) as n
  from all_acc x
  cross join b
  left join acct_state a on a.account_id = x.account_id
  left join blast_cohort c on c.account_id = x.account_id and c.blast_id = b.blast_id
  group by 1, 2, 3, 4", blast))
print(flow)
cat("Total accounts in diagram:", format(sum(flow$n), big.mark = ","), "\n")

# Each box = a group of accounts; box height and ribbon thickness are proportional to the
# number of accounts. Each box splits into the boxes to its right; the % shows the share of
# its parent. Counts come from `flow` (one row per path through the splits).
N <- function(cond) sum(flow$n[cond])
tree <- data.frame(
  id     = c("all", "appr", "before", "elig", "win", "trt", "ctl", "new", "old", "ordered", "after", "never"),
  parent = c(NA, "all", "appr", "before", "elig", "win", "win", "elig", "elig", "before", "appr", "all"),
  label  = c("All accounts\nin the event log", "Approved", "Approved\nbefore blast",
             "Eligible\n(no order yet)", sprintf("In window\n(%g-%g days)", win[1], win[2]),
             "Treated\n(got blast promo)", "Control\n(no blast promo)",
             sprintf("Too new\n(< %g days)", win[1]), sprintf("Too old\n(> %g days)", win[2]),
             "Already ordered\nor shipped", "Approved\nafter blast", "Never approved"),
  n      = c(N(TRUE), N(flow$s1 != "Never approved"), N(flow$s1 == "Approved before blast"),
             N(flow$s2 == "Eligible (no order yet)"), N(flow$s3 == "In window"),
             N(flow$s4 == "Treated"), N(flow$s4 == "Control"),
             N(flow$s3 == "Too new (below window)"), N(flow$s3 == "Too old (above window)"),
             N(flow$s2 == "Already ordered or shipped"), N(flow$s1 == "Approved after blast"),
             N(flow$s1 == "Never approved")),
  stringsAsFactors = FALSE
)
die  <- "#d3d7dc"   # groups that drop out of the analysis
survive <- "#4c8dc9"   # groups that stay on the path to the analysis dataset

pal <- c(
  all     = survive,
  appr    = survive,
  before  = survive,
  elig    = survive,
  win     = survive,
  trt     = "#4cc961",  # treated
  ctl     = "#f2e05a",  # control
  new     = die,
  old     = die,
  ordered = die,
  after   = die,
  never   = die
)
tree$color <- unname(pal[tree$id])

total <- tree$n[1]
gap   <- 0.03                      # vertical gap between boxes (as a share of the total)
tree$h <- tree$n / total
tree$depth <- 0; tree$y0 <- 0; tree$ys0 <- 0   # y0 = box top; ys0 = where its ribbon leaves the parent
for (i in seq_len(nrow(tree))[-1]) {
  p   <- match(tree$parent[i], tree$id)
  sib <- which(tree$parent == tree$parent[i] & seq_len(nrow(tree)) < i)
  tree$depth[i] <- tree$depth[p] + 1
  tree$ys0[i]   <- tree$y0[p] + sum(tree$h[sib])
  tree$y0[i]    <- tree$ys0[i] + length(sib) * gap
}
tree$pct_parent <- ifelse(is.na(tree$parent), 1, tree$n / tree$n[match(tree$parent, tree$id)])
pct_txt <- ifelse(tree$pct_parent < 0.001, "<0.1%", percent(tree$pct_parent, accuracy = 0.1))
tree$text <- ifelse(is.na(tree$parent),
                    sprintf("%s\n%s", tree$label, comma(tree$n)),
                    sprintf("%s\n%s (%s of parent)", tree$label, comma(tree$n), pct_txt))

bw <- 0.07                          # box width in x units
t  <- seq(0, 1, length.out = 40); s <- t * t * (3 - 2 * t)
ribbons <- do.call(rbind, lapply(seq_len(nrow(tree))[-1], function(i) {
  p <- match(tree$parent[i], tree$id)
  xp <- tree$depth[p] + bw / 2; xc <- tree$depth[i] - bw / 2
  top <- tree$ys0[i] + (tree$y0[i] - tree$ys0[i]) * s
  data.frame(id = tree$id[i], x = xp + (xc - xp) * t, ymin = top, ymax = top + tree$h[i])
}))
ribbons$color <- tree$color[match(ribbons$id, tree$id)]

p6 <- ggplot() +
  geom_ribbon(data = ribbons, aes(x, ymin = ymin, ymax = ymax, group = id, fill = color), alpha = 0.55) +
  geom_rect(data = tree, aes(xmin = depth - bw / 2, xmax = depth + bw / 2,
                             ymin = y0, ymax = y0 + h, fill = color), color = "grey30", linewidth = 0.3) +
  geom_label(data = tree, aes(x = depth + bw / 2 + 0.03, y = y0 + h / 2, label = text),
             hjust = 0, size = 3.1, lineheight = 0.95, linewidth = 0, fill = alpha("white", 0.85)) +
  scale_fill_identity() +
  scale_y_reverse() +
  scale_x_continuous(expand = expansion(add = c(0.1, 1.1))) +
  labs(title = "From all accounts to the analysis dataset (2021-12-17 blast)",
       subtitle = "Box height and ribbon width are proportional to the number of accounts (account_id)") +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), plot.margin = margin(10, 10, 10, 10))
ggsave("figures/06_cohort_tree.png", p6, width = 14, height = 9, dpi = 150)

dbDisconnect(con, shutdown = TRUE)
