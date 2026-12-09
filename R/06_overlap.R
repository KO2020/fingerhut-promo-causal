# Step 4: propensity model on the adjustment set, overlap (positivity) check, weighted-means sanity table.
# Adjustment set (DAG, minimal set after Channel -> Y was added, Dec 6): ActPre, ApprDate, Channel, Engage, PriorDecl, PromoHist.
# Class coverage: positivity (L04 slide 12), IPW (L04 slides 9-11). Trimming / love plots are NOT taught,
# so we only LOOK at overlap and report how extreme the weights are; the handling decision is Layla's.
# Needs blast_features (sql/06). Packages: DBI, duckdb, mgcv, ggplot2. Run from the repo root.

library(DBI); library(duckdb); library(mgcv); library(ggplot2)


# ---- Specification switch (Dec 7) ---------------------------------------------------------------
# SPEC <- "main"    (default) no Mailed -> Y, so Mailed is NOT in the adjustment set.
# SPEC <- "mailed"  (v2 sensitivity) same DAG plus Mailed -> Y, so Mailed IS in the adjustment set.
#                   Both specs share the same Mailed structure otherwise: ApprDate -> Mailed -> A and a shared cause (L_Mail) of
#                   Mailed, PromoHist, ActPre and Engage (the data reject Mailed _||_ PromoHist / ActPre / Engage without it).
#                   All outputs get a "_v2" suffix so the main results are not overwritten.
# Set it BEFORE sourcing a script, e.g.  SPEC <- "mailed"; source("R/02_dag.R")   and remove it afterwards: rm(SPEC)
if (!exists("SPEC")) SPEC <- "main"
stopifnot(SPEC %in% c("main", "mailed"))
SFX <- if (SPEC == "mailed") "_v2" else ""
cat("Specification:", SPEC, if (SPEC == "mailed") "(v2: same DAG plus Mailed -> Y, Mailed in the adjustment set)" else "", "\n")
dir.create("results", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE)
con <- DBI::dbConnect(drv)
raw <- DBI::dbGetQuery(con, "select * from blast_features where blast_id = '2021-12-17'")
DBI::dbDisconnect(con, shutdown = TRUE)

d <- data.frame(
  A         = as.integer(raw$treated),
  ActPre    = as.integer(raw$n_account_activation > 0),
  Channel   = as.integer(raw$appr_channel == "phone"),
  ApprDate  = raw$days_since_appr,
  Engage    = log1p(raw$n_browse_products + raw$n_view_cart + raw$n_add_to_cart + raw$n_begin_checkout),
  PriorDecl = as.integer(raw$n_prior_declines > 0),
  PromoHist = factor(pmin(raw$n_promo_days, 4)),
  Recency   = ifelse(is.na(raw$d_last_event_customer), raw$days_since_appr, raw$d_last_event_customer),
  Mailed    = as.integer(raw$n_catalog_mail > 0)
)
cat("Accounts with no customer event before the burst (recency set to days since approval):",
    sum(is.na(raw$d_last_event_customer)), "\n")
cat("Accounts:", nrow(d), " treated share:", round(mean(d$A), 3), "\n")

# ---- 1. Propensity model: P(A = 1 | adjustment set) -----------------------------------------
# ApprDate and Engage enter flexibly (smooth terms), as agreed (inclusion varies a lot with days since approval).
# Dec 7: recency-including DAG is PRIMARY. USE_RECENCY <- FALSE reproduces the earlier set (sensitivity comparison).
USE_RECENCY <- TRUE
USE_MAILED  <- (SPEC == "mailed")   # Dec 7 decision: Mailed not in the adjustment set. FALSE = drop Mailed from the propensity model (it predicts A strongly but not Y; see Dec 7 notes)
# Dec 8: k raised (ApprDate 10 -> 60, Recency 8 -> 30) after gam.check showed both smooths hitting their k limit; Engage k = 5 passes.
f_ps <- A ~ ActPre + Channel + s(ApprDate, k = 60) + s(Engage, k = 5) + PriorDecl + PromoHist
if (USE_RECENCY) f_ps <- update(f_ps, . ~ . + s(Recency, k = 30))
if (USE_MAILED)  f_ps <- update(f_ps, . ~ . + Mailed)
ps_fit <- gam(f_ps, family = binomial(), data = d)
print(summary(ps_fit))
d$ps <- as.numeric(predict(ps_fit, type = "response"))

# ---- 2. Overlap: how extreme are the propensities? ------------------------------------------
cat("\nPropensity quantiles by group:\n")
print(do.call(rbind, tapply(d$ps, d$A, quantile, probs = c(0, .01, .05, .25, .5, .75, .95, .99, 1))))
cuts <- c(0.01, 0.02, 0.05, 0.95, 0.98, 0.99)
cat("\nShare of accounts below / above the cut points:\n")
print(data.frame(cut = cuts,
                 share = c(mean(d$ps < .01), mean(d$ps < .02), mean(d$ps < .05),
                           mean(d$ps > .95), mean(d$ps > .98), mean(d$ps > .99))))

p1 <- ggplot(d, aes(ps, fill = factor(A, labels = c("Control", "Treated")))) +
  geom_histogram(bins = 50, position = "identity", alpha = 0.55) +
  scale_fill_manual(values = c("grey40", "tomato")) +
  labs(x = "Estimated propensity score", y = "Accounts", fill = NULL,
       title = "Overlap: propensity of getting the 12-17 blast") +
  theme_minimal()
ggsave(paste0("figures/10_overlap", SFX, ".png"), p1, width = 7, height = 4.2, dpi = 150)

# ---- 3. IPW weights (ATE): how big do they get? -----------------------------------------------
d$w <- ifelse(d$A == 1, 1 / d$ps, 1 / (1 - d$ps))
ess <- function(w) sum(w)^2 / sum(w^2)       # effective sample size (Kish)
cat("\nWeight summary (ATE weights):\n")
for (g in 0:1) {
  w <- d$w[d$A == g]
  cat(sprintf("  group %d: n=%d, mean=%.2f, p99=%.1f, max=%.1f, effective n=%.0f\n",
              g, length(w), mean(w), quantile(w, .99), max(w), ess(w)))
}
cat(sprintf("  largest weight = %.2f%% of total weight in its group\n",
            100 * max(c(max(d$w[d$A == 1]) / sum(d$w[d$A == 1]), max(d$w[d$A == 0]) / sum(d$w[d$A == 0])))))

# ---- 4. Sanity table: weighted covariate means should match the whole cohort ------------------
covs <- data.frame(ActPre = d$ActPre, Channel = d$Channel, ApprDate = d$ApprDate, Engage = d$Engage,
                   PriorDecl = d$PriorDecl, Recency = d$Recency, Mailed = d$Mailed,
                   Promo0 = as.numeric(d$PromoHist == "0"), Promo1 = as.numeric(d$PromoHist == "1"),
                   Promo2 = as.numeric(d$PromoHist == "2"), Promo3 = as.numeric(d$PromoHist == "3"),
                   Promo4plus = as.numeric(d$PromoHist == "4"))
wm <- function(x, w) sum(x * w) / sum(w)
tab <- data.frame(
  covariate = names(covs),
  everyone = sapply(covs, mean),
  treated_raw = sapply(covs, function(x) mean(x[d$A == 1])),
  control_raw = sapply(covs, function(x) mean(x[d$A == 0])),
  treated_ipw = sapply(covs, function(x) wm(x[d$A == 1], d$w[d$A == 1])),
  control_ipw = sapply(covs, function(x) wm(x[d$A == 0], d$w[d$A == 0]))
)
cat("\nCovariate means (IPW groups should be close to 'everyone'):\n")
print(format(tab, digits = 3), row.names = FALSE)

write.csv(tab, paste0("results/06_overlap_means", SFX, ".csv"), row.names = FALSE)

# ---- 5. Variant: propensity model with interactions (same adjustment set, richer functional form) ----
# Smooths of ApprDate and Engage are allowed to differ by promo history, plus ActPre x Engage; Recency enters as a smooth (as in the main model).
f_ps2 <- A ~ ActPre + Channel + PriorDecl + PromoHist + ActPre:Engage +
  s(ApprDate, k = 8) + s(Engage, k = 5) +
  s(ApprDate, by = PromoHist, k = 6) + s(Engage, by = PromoHist, k = 4) +
  s(Recency, k = 8)                            # Dec 7: same adjustment set as the main model
if (USE_MAILED) f_ps2 <- update(f_ps2, . ~ . + Mailed)   # v2 spec only
ps_fit2 <- gam(f_ps2, family = binomial(), data = d)
d$ps2 <- as.numeric(predict(ps_fit2, type = "response"))
d$w2 <- ifelse(d$A == 1, 1 / d$ps2, 1 / (1 - d$ps2))
cat("\n=== Interaction model ===\nAIC main-effects model:", round(AIC(ps_fit)), " interaction model:", round(AIC(ps_fit2)), "\n")
cat("Share of accounts: ps<0.02:", round(mean(d$ps2 < .02), 4), " ps>0.95:", round(mean(d$ps2 > .95), 4),
    " ps>0.98:", round(mean(d$ps2 > .98), 4), "\n")
for (g in 0:1) {
  w <- d$w2[d$A == g]
  cat(sprintf("  group %d: mean=%.2f, p99=%.1f, max=%.1f, effective n=%.0f\n",
              g, mean(w), quantile(w, .99), max(w), ess(w)))
}
tab2 <- data.frame(
  covariate = names(covs), everyone = sapply(covs, mean),
  treated_ipw_main = tab$treated_ipw, control_ipw_main = tab$control_ipw,
  treated_ipw_int = sapply(covs, function(x) wm(x[d$A == 1], d$w2[d$A == 1])),
  control_ipw_int = sapply(covs, function(x) wm(x[d$A == 0], d$w2[d$A == 0]))
)
cat("\nWeighted means, main-effects vs interaction model (target = 'everyone'):\n")
print(format(tab2, digits = 3), row.names = FALSE)
write.csv(tab2, paste0("results/06_overlap_means_interaction", SFX, ".csv"), row.names = FALSE)

p2 <- ggplot(d, aes(ps2, fill = factor(A, labels = c("Control", "Treated")))) +
  geom_histogram(bins = 50, position = "identity", alpha = 0.55) +
  scale_fill_manual(values = c("grey40", "tomato")) +
  labs(x = "Estimated propensity score (interaction model)", y = "Accounts", fill = NULL,
       title = "Overlap, interaction model") + theme_minimal()
ggsave(paste0("figures/10_overlap_interaction", SFX, ".png"), p2, width = 7, height = 4.2, dpi = 150)
