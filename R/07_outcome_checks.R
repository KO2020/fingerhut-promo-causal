# Step 5: outcome definition, contamination, Channel -> Y check, and the remaining DAG statements (ActPost / Order).
# Cohort: 2021-12-17 blast, in-window accounts (blast_features, sql/06). Time-zero = burst start.
#   Y_W   = shipped within W days of burst start (W = 45 main, just before the next blast; 30 / 60 / 90 for sensitivity, 60 and 90 include later blasts)
#   Order = first order placed within W days after burst start
#   ActPost = account activation within W days after burst start (accounts not yet activated at the burst)
# Raw treated-vs-control rates printed here are NOT causal estimates (no adjustment); they are for orientation.
# Needs blast_features, blasts, acct_state, events. Packages: DBI, duckdb, mgcv. Run from the repo root.

library(DBI); library(duckdb); library(mgcv)

# ---- Specification switch (Dec 7) ---------------------------------------------------------------
# SPEC <- "main" (default): no Mailed -> Y, Mailed not in the adjustment set.  SPEC <- "mailed": v2 = same DAG plus Mailed -> Y, Mailed in the set.
# Set it BEFORE sourcing, e.g.  SPEC <- "mailed"; source("R/07_outcome_checks.R")   and remove it afterwards: rm(SPEC)
if (!exists("SPEC")) SPEC <- "main"
stopifnot(SPEC %in% c("main", "mailed"))
SFX <- if (SPEC == "mailed") "_v2" else ""
cat("Specification:", SPEC, "\n")
W_MAIN <- 45; W_GRID <- c(30, 45, 60, 90)

drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE)
con <- DBI::dbConnect(drv)

sql <- "
with c as (
  select f.blast_id, f.account_id, f.treated, f.appr_channel, f.days_since_appr, f.n_account_activation,
         f.n_browse_products, f.n_view_cart, f.n_add_to_cart, f.n_begin_checkout,
         f.n_prior_declines, f.n_preapp_3rd_party, f.n_promo_days,
         f.n_catalog_mail, f.d_last_event_customer,
         epoch(b.burst_start) as bs, epoch(b.burst_end) as be,
         epoch(a.t_ship) as ts, epoch(a.t_order) as to_
  from blast_features f
  join blasts b on b.blast_id = f.blast_id
  join acct_state a on a.account_id = f.account_id
  where f.blast_id = '2021-12-17'),
act as (
  select c.account_id, min(epoch(e.event_timestamp)) as t_act
  from c join events e on e.account_id = c.account_id and e.event_name = 'account_activitation'
       and epoch(e.event_timestamp) > c.bs and epoch(e.event_timestamp) <= c.bs + 90 * 86400
  group by 1),
promo as (
  select c.account_id, count(distinct cast(floor(epoch(e.event_timestamp) / 60) as bigint)) as n_other_promo_min,
         min(epoch(e.event_timestamp)) as t_other_promo
  from c join events e on e.account_id = c.account_id and e.event_name = 'promotion_created'
       and epoch(e.event_timestamp) > c.be and epoch(e.event_timestamp) <= c.bs + 90 * 86400
  group by 1)
select c.*, act.t_act, promo.t_other_promo
from c left join act on act.account_id = c.account_id
       left join promo on promo.account_id = c.account_id"
raw <- DBI::dbGetQuery(con, sql)
DBI::dbDisconnect(con, shutdown = TRUE)
day <- 86400
cat("Accounts:", nrow(raw), " treated:", sum(raw$treated), "\n")

d <- data.frame(
  A = as.integer(raw$treated),
  ActPre = as.integer(raw$n_account_activation > 0),
  ApprDate = raw$days_since_appr,
  Channel = as.integer(raw$appr_channel == "phone"),
  Engage = log1p(raw$n_browse_products + raw$n_view_cart + raw$n_add_to_cart + raw$n_begin_checkout),
  PriorDecl = as.integer(raw$n_prior_declines > 0),
  PreApp = as.integer(raw$n_preapp_3rd_party > 0),
  PromoHist = pmin(raw$n_promo_days, 4),
  Recency = ifelse(is.na(raw$d_last_event_customer), raw$days_since_appr, raw$d_last_event_customer),
  Mailed = as.integer(raw$n_catalog_mail > 0)
)
d$PromoHistF <- factor(d$PromoHist)
since <- function(t) (t - raw$bs) / day            # days after burst start (NA if no event)

# ---- 1. Outcome by window W (raw rates, NOT causal) -------------------------------------------------------
ship_d <- since(raw$ts); ord_d <- since(raw$to_)
cat("\nShipments before burst start (should be 0):", sum(ship_d < 0, na.rm = TRUE),
    "  shipments inside the burst minutes:", sum(ship_d >= 0 & ship_d <= (raw$be - raw$bs) / day, na.rm = TRUE), "\n")
out <- do.call(rbind, lapply(W_GRID, function(W) {
  y <- !is.na(ship_d) & ship_d >= 0 & ship_d <= W
  data.frame(W = W, shipped_treated = round(100 * mean(y[d$A == 1]), 2),
             shipped_control = round(100 * mean(y[d$A == 0]), 2), shipped_all = round(100 * mean(y), 2))
}))
cat("\nShare shipped within W days (%), raw by group (unadjusted, not a causal effect):\n"); print(out, row.names = FALSE)
d$Y <- as.integer(!is.na(ship_d) & ship_d >= 0 & ship_d <= W_MAIN)
d$Order <- as.integer(!is.na(ord_d) & ord_d > 0 & ord_d <= W_MAIN)
d$ActPost <- as.integer(!is.na(since(raw$t_act)) & since(raw$t_act) <= W_MAIN & d$ActPre == 0)

# ---- 2. Contamination: another (non-burst) promo after the burst, within W -----------------------------
cat("\nShare receiving ANOTHER promo after the burst, within W days:\n")
cont <- do.call(rbind, lapply(W_GRID, function(W) {
  x <- !is.na(raw$t_other_promo) & (raw$t_other_promo - raw$bs) / day <= W
  data.frame(W = W, treated = round(100 * mean(x[d$A == 1]), 2), control = round(100 * mean(x[d$A == 0]), 2))
}))
print(cont, row.names = FALSE)
cat("Of Y = 1 (shipped within", W_MAIN, "days) accounts, share who got another promo before shipping:\n")
x60 <- !is.na(raw$t_other_promo) & !is.na(ship_d) & raw$t_other_promo < raw$ts
print(round(c(treated = 100 * mean(x60[d$A == 1 & d$Y == 1]), control = 100 * mean(x60[d$A == 0 & d$Y == 1])), 1))

# ---- 3. Does Channel still predict Y given the adjustment set? ----------------------------------------------
# If so, the DAG needs Channel -> Y and Channel belongs in the adjustment set.
# Run in CONTROLS only (no blast in play) and in everyone (with A in the model).
f_base <- Y ~ ActPre + s(ApprDate, k = 8) + s(Engage, k = 5) + PriorDecl + PromoHistF + s(Recency, k = 8)
if (SPEC == "mailed") f_base <- update(f_base, . ~ . + Mailed)   # v2 spec: Mailed is in the adjustment set
chan <- function(data, with_A) {
  f1 <- if (with_A) update(f_base, . ~ . + A) else f_base
  m0 <- gam(f1, family = binomial(), data = data)
  m1 <- gam(update(f1, . ~ . + Channel), family = binomial(), data = data)
  s <- summary(m1)$p.table["Channel", ]
  cat(sprintf("  n=%d, phone accounts=%d (shipped: %d); Channel coef=%.3f (SE %.3f), OR=%.2f [%.2f, %.2f], p=%.3f; AIC drop=%.1f\n",
              nrow(data), sum(data$Channel), sum(data$Y[data$Channel == 1]), s[1], s[2], exp(s[1]),
              exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), s[4], AIC(m0) - AIC(m1)))
}
cat("\nChannel -> Y check (outcome: shipped within", W_MAIN, "days), adjusting for the main set:\n")
cat("Controls only:\n"); chan(d[d$A == 0, ], FALSE)
cat("Everyone (A in the model):\n"); chan(d, TRUE)
# Does the mailing / recency predict shipping in controls (no blast in play)? Supports Mailed -> Y and Recency -> Y.
cat("\nMailed -> Y, controls only (adjusting for the other set members; in the v2 spec Mailed is already in the base model):\n")
m_mail <- gam(update(f_base, . ~ . + Channel + Mailed), family = binomial(), data = d[d$A == 0, ])
print(round(summary(m_mail)$p.table["Mailed", ], 4))
cat("Raw shipped rate in controls: mailed", round(100 * mean(d$Y[d$A == 0 & d$Mailed == 1]), 2),
    "% vs never mailed", round(100 * mean(d$Y[d$A == 0 & d$Mailed == 0]), 2), "%\n")
cat("Raw shipped rate: phone", round(100 * mean(d$Y[d$Channel == 1]), 2), "% vs web", round(100 * mean(d$Y[d$Channel == 0]), 2), "%\n")

# ---- 4. Remaining DAG statements: ActPost (and Order) independent of the pre-blast variables given A, ActPre ----
# Statements (after Order -> ActPost was added): ActPost _||_ {ApprDate, Channel, Engage, PreApp, PriorDecl, PromoHist} | A, ActPre, Order.
# Check: logistic regression of the post-burst activation indicator on A, ActPre and one variable at a time.
# Effect = odds ratio per 1 SD (binary variables: 0 -> 1). Large samples make p tiny, so compare with the A row
# (an arrow the DAG already has: A -> ActPost).
cat("\nActPost check (activated after the burst within", W_MAIN, "days; base rate:", round(100 * mean(d$ActPost), 2), "%)\n")
xs <- c("ApprDate", "Channel", "Engage", "PreApp", "PriorDecl", "PromoHist", "Recency", "Mailed")
rows <- lapply(xs, function(x) {
  v <- d[[x]]; sc <- if (length(unique(v)) > 2) sd(v) else 1
  dd <- d; dd$X <- v / sc
  m <- glm(ActPost ~ A + ActPre + Order + X, family = binomial(), data = dd)
  s <- summary(m)$coefficients["X", ]
  data.frame(variable = x, OR_per_unit = round(exp(s[1]), 2), z = round(s[3], 1))
})
ref <- summary(glm(ActPost ~ A + ActPre + Order, family = binomial(), data = d))$coefficients["A", ]
tab <- rbind(do.call(rbind, rows), data.frame(variable = "A (reference arrow A -> ActPost)", OR_per_unit = round(exp(ref[1]), 2), z = round(ref[3], 1)))
print(tab, row.names = FALSE)
write.csv(tab, paste0("results/07_actpost_checks", SFX, ".csv"), row.names = FALSE)
write.csv(rbind(cbind(table = "outcome_by_W", out[, 1:4]), data.frame(table = "contamination", W = cont$W, shipped_treated = cont$treated, shipped_control = cont$control, shipped_all = NA)),
          paste0("results/07_outcome_contamination", SFX, ".csv"), row.names = FALSE)
