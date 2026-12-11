# Effect of the 12-17 blast promo on shipping within W days
# Methods: raw difference (TV), IPW, outcome regression, AIPW, DML (Lecture 4)
#
# X = got the promo (A in the DAG), Y = shipped within W days, Z = adjustment set (R/02_dag.R)
# Needs: blast_features (sql 06), blasts (sql 04), acct_state (sql 02). Packages: DBI, duckdb, mgcv
#
# Each estimator is a per-account score; estimate = mean(score), CI = bootstrap of the mean
# (DML: mean +/- 1.96 SE). run_methods() runs all methods for one adjustment set.

library(DBI); library(duckdb); library(mgcv)

# ---- 0. Settings and helpers ---------------------------------------------------------------

W    <- 45     # success window, days (next blast starts at day 45.3; see R/08)
B    <- 500    # bootstrap resamples
SEED <- 2026

# plus_recency = main adjustment set (DAG back-door set); current = same set without Recency, for comparison
adj_sets <- list(
  current      = ~ ActPre + Channel + s(ApprDate, k = 60) + s(Engage, k = 5) + PriorDecl + PromoHist,
  plus_recency = ~ ActPre + Channel + s(ApprDate, k = 60) + s(Engage, k = 5) + PriorDecl + PromoHist +
                   s(Recency, k = 30)
)

clip01 <- function(p, eps = 1e-3) pmin(pmax(p, eps), 1 - eps)   # bound propensities away from 0 and 1
pct    <- function(x, digits = 2) ifelse(is.na(x), "-", paste0(formatC(100 * x, format = "f", digits = digits), "%"))

# Basic bootstrap CI for mean(score). Models are not refit per resample, so the CI is too narrow
# (most of all for outcome regression).
boot_ci <- function(sc, B_ = B, seed = SEED) {
  est <- mean(sc)
  set.seed(seed)
  boot <- replicate(B_, mean(sc[sample.int(length(sc), replace = TRUE)]))
  unname(c(2 * est - quantile(boot, 0.975),    # lower bound
           2 * est - quantile(boot, 0.025)))   # upper bound
}

# Estimate and CI from a per-account score
summarise_score <- function(method, sc) {
  ci <- boot_ci(sc)
  data.frame(method = method, est = mean(sc), lo = ci[1], hi = ci[2])
}

# DML: cross-fitted AIPW; each fold is scored with models fit on the other K - 1 folds
cf_aipw <- function(d, f_z, K = 5) {
  n   <- nrow(d)
  fld <- sample(rep(seq_len(K), length.out = n))   # fold label per account
  s1 <- s0 <- rep(NA_real_, n)
  for (k in seq_len(K)) {
    tst <- fld == k     # scored
    trn <- !tst         # used for fitting

    m_pi <- bam(update(f_z, X ~ .),     family = binomial, data = d[trn, ], discrete = TRUE)
    m_mu <- bam(update(f_z, Y ~ X + .), family = binomial, data = d[trn, ], discrete = TRUE)

    p  <- clip01(predict(m_pi, newdata = d[tst, ], type = "response"))
    m1 <- predict(m_mu, newdata = transform(d[tst, ], X = 1), type = "response")
    m0 <- predict(m_mu, newdata = transform(d[tst, ], X = 0), type = "response")

    xt <- d$X[tst];  yt <- d$Y[tst]
    # AIPW score by arm; ATE score = s1 - s0
    s1[tst] <- m1 + xt * (yt - m1) / p
    s0[tst] <- m0 + (1 - xt) * (yt - m0) / (1 - p)
  }
  list(s1 = s1, s0 = s0)
}

# All adjusted methods for one adjustment set f_z; one row per method
run_methods <- function(d, f_z) {
  x <- d$X
  y <- d$Y

  # Propensity model: pi(Z) = P(X = 1 | Z)
  fit_pi <- bam(update(f_z, X ~ .), family = binomial, data = d, discrete = TRUE)
  pi     <- clip01(fitted(fit_pi))

  # Outcome model: P(Y = 1 | X, Z), predicted at X = 1 (mu1) and X = 0 (mu0) for every account.
  # bam() is gam() for large n; k = 60/30 as in R/06 (gam.check flagged smaller k).
  fit_y <- bam(update(f_z, Y ~ X + .), family = binomial, data = d, discrete = TRUE)
  mu1   <- predict(fit_y, newdata = transform(d, X = 1), type = "response")
  mu0   <- predict(fit_y, newdata = transform(d, X = 0), type = "response")

  # IPW: inverse probability of the treatment received
  sc_ipw <- x * y / pi - (1 - x) * y / (1 - pi)

  # Outcome regression (g-computation)
  sc_or <- mu1 - mu0

  # AIPW: outcome regression plus IPW-weighted residuals
  sc_aipw <- (mu1 - mu0) + x * (y - mu1) / pi - (1 - x) * (y - mu0) / (1 - pi)

  # DML: cross-fitted AIPW; CI from sd(score) / sqrt(n)
  set.seed(SEED)                     # same folds for every adjustment set
  out     <- cf_aipw(d, f_z)
  sc_dml  <- out$s1 - out$s0
  ATE_dml <- mean(sc_dml)
  se_dml  <- sd(sc_dml) / sqrt(length(sc_dml))

  rbind(
    summarise_score("IPW",                sc_ipw),
    summarise_score("Outcome regression", sc_or),
    summarise_score("AIPW",               sc_aipw),
    data.frame(method = "DML", est = ATE_dml, lo = ATE_dml - 1.96 * se_dml, hi = ATE_dml + 1.96 * se_dml)
  )
}

# ---- 1. Data -------------------------------------------------------------------------------

# Functions so R/12 can build the 02-01 cohort the same way
load_blast <- function(blast_id) {
  con <- dbConnect(duckdb(), dbdir = "project.duckdb", read_only = TRUE)
  on.exit(dbDisconnect(con, shutdown = TRUE))
  dbGetQuery(con, sprintf("
    select f.*,
           epoch(b.burst_start) as bs,
           epoch(a.t_ship)      as ts
    from blast_features f
    join blasts b     on f.blast_id = b.blast_id
    join acct_state a on a.account_id = f.account_id
    where f.blast_id = '%s'
  ", blast_id))
}

build_d <- function(raw, W) {
  data.frame(
    X         = as.integer(raw$treated),
    ActPre    = as.integer(raw$n_account_activation > 0),
    Channel   = as.integer(raw$appr_channel == "phone"),
    ApprDate  = raw$days_since_appr,
    Engage    = log1p(raw$n_browse_products + raw$n_view_cart + raw$n_add_to_cart + raw$n_begin_checkout),
    PriorDecl = as.integer(raw$n_prior_declines > 0),
    PromoHist = factor(pmin(raw$n_promo_days, 4), levels = 0:4),
    Y         = as.integer(!is.na(raw$ts) & (raw$ts - raw$bs) / 86400 <= W), # shipped within W days of burst start
    # Recency: days since the last customer event (excludes promos and catalog mailings);
    # accounts with none get days since approval, as in R/06
    Recency   = ifelse(is.na(raw$d_last_event_customer), raw$days_since_appr, raw$d_last_event_customer)
  )
}

raw <- load_blast("2021-12-17")
d   <- build_d(raw, W)
stopifnot(nrow(d) == 141985, sum(d$X) == 87916, !anyNA(d))

# ---- 2. Estimates -------------------------------------------------------------------------

# Raw difference (no adjustment)
TV <- mean(d$Y[d$X == 1]) - mean(d$Y[d$X == 0])

# Adjusted methods for each adjustment set (~40 s per set)
results <- do.call(rbind, lapply(names(adj_sets), function(nm) {
  cbind(set = nm, run_methods(d, adj_sets[[nm]]))
}))
results <- rbind(data.frame(set = "none", method = "TV (raw)", est = TV, lo = NA, hi = NA), results)

# ---- 3. Results ----------------------------------------------------------------------------

print(transform(results, est = pct(est), lo = pct(lo), hi = pct(hi)), row.names = FALSE)

# ---- 4. Save for the write-up ------------------------------------------------------------
# results/09_effects.csv        estimates as proportions
# results/09_effects_table.tex  LaTeX table
# results/09_numbers.tex        LaTeX macros, e.g. \dmlRecency{}, \dmlRecencyCI{} (percentage points)

dir.create("results", showWarnings = FALSE)
write.csv(results, "results/09_effects.csv", row.names = FALSE)

pp  <- function(v) gsub("-", "$-$", sprintf("%.2f", 100 * v), fixed = TRUE)   # proportion -> percentage points
ci  <- function(lo, hi) ifelse(is.na(lo), "--", paste0("[", pp(lo), ", ", pp(hi), "]"))
gen <- "% Generated by R/09_effect_estimate.R - do not edit by hand; rerun the script instead."

# Table, one block per adjustment set
set_label <- c(none = "No adjustment", current = "Without customer recency",
               plus_recency = "Main adjustment set (DAG, includes recency)")
method_label <- c("TV (raw)" = "Raw difference", "IPW" = "IPW",
                  "Outcome regression" = "Outcome regression$^\\dagger$",
                  "AIPW" = "AIPW", "DML" = "DML (cross-fitted AIPW)")
tab <- c(gen,
         "\\begin{tabular}{lrr}", "\\toprule",
         "Method & Estimate (pp) & 95\\% CI \\\\", "\\midrule")
for (s in unique(results$set)) {
  r <- results[results$set == s, ]
  tab <- c(tab, sprintf("\\multicolumn{3}{l}{\\textit{%s}} \\\\", set_label[[s]]),
           sprintf("\\quad %s & %s & %s \\\\", method_label[r$method], pp(r$est), ci(r$lo, r$hi)))
  if (s != tail(unique(results$set), 1)) tab <- c(tab, "\\addlinespace")
}
tab <- c(tab, "\\bottomrule", "\\end{tabular}",
         "% dagger: bootstrap holds the fitted outcome model fixed, so its interval understates uncertainty.")
writeLines(tab, "results/09_effects_table.tex")

# Macros: \<method><Set>, plus Lo, Hi and CI versions (letters only in LaTeX macro names)
method_key <- c("TV (raw)" = "tv", "IPW" = "ipw", "Outcome regression" = "or", "AIPW" = "aipw", "DML" = "dml")
set_key    <- c(none = "", current = "Current", plus_recency = "Recency")
mac <- function(name, value) sprintf("\\newcommand{\\%s}{%s}", name, value)
nums <- gen
for (i in seq_len(nrow(results))) {
  nm   <- paste0(method_key[[results$method[i]]], set_key[[results$set[i]]])
  nums <- c(nums, mac(nm, pp(results$est[i])))
  if (!is.na(results$lo[i]))
    nums <- c(nums, mac(paste0(nm, "Lo"), pp(results$lo[i])), mac(paste0(nm, "Hi"), pp(results$hi[i])),
              mac(paste0(nm, "CI"), ci(results$lo[i], results$hi[i])))
}
nums <- c(nums,
          mac("nAccounts",   format(nrow(d), big.mark = ",")),
          mac("nTreated",    format(sum(d$X), big.mark = ",")),
          mac("nControl",    format(sum(1 - d$X), big.mark = ",")),
          mac("shipWindow",  W),
          mac("shipTreated", pp(mean(d$Y[d$X == 1]))),
          mac("shipControl", pp(mean(d$Y[d$X == 0]))))
writeLines(nums, "results/09_numbers.tex")

cat("\nSaved results/09_effects.csv, results/09_effects_table.tex, results/09_numbers.tex\n")
