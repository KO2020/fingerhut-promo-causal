# Effect of the 12-17 blast promo on shipping within W days
# Methods: TV (raw), IPW, outcome regression, AIPW, DML - following the Lecture 4 vignette
#
# Notation (course): X = got the promo (Layla's DAG calls it A), Y = shipped within W days,
#                    Z = adjustment set (back-door set from R/02_dag.R)
# Needs: blast_features (sql 06), blasts (sql 04), acct_state (sql 02). Packages: DBI, duckdb, mgcv
#
# Every estimator below is written as a per-account SCORE; the estimate is mean(score) and the
# CI is a bootstrap of that mean (DML: mean +/- 1.96 SE). run_methods() does this for one adjustment
# set; section 2 loops it over adj_sets.

library(DBI); library(duckdb); library(mgcv)

# ---- 0. Settings and helpers ---------------------------------------------------------------

W    <- 45     # success window, days (next blast starts at day 45.3; see R/08)
B    <- 500    # bootstrap resamples
SEED <- 2026

# plus_recency is the MAIN set (the DAG's back-door set since Dec 7); current = the same set without
# Recency, kept as a comparison. Keys kept as they are so the LaTeX macro names don't change.
adj_sets <- list(
  current      = ~ ActPre + Channel + s(ApprDate, k = 60) + s(Engage, k = 5) + PriorDecl + PromoHist,
  plus_recency = ~ ActPre + Channel + s(ApprDate, k = 60) + s(Engage, k = 5) + PriorDecl + PromoHist +
                   s(Recency, k = 30)
)

clip01 <- function(p, eps = 1e-3) pmin(pmax(p, eps), 1 - eps)   # keep propensities away from 0 and 1
pct    <- function(x, digits = 2) ifelse(is.na(x), "-", paste0(formatC(100 * x, format = "f", digits = digits), "%"))

# Basic bootstrap CI for mean(score): resample accounts, recompute the mean, reflect around the estimate.
# Note: the models behind the score are NOT refit on each resample, so this understates uncertainty
# (badly for outcome regression - see the vignette's "how can the bootstrap be improved?").
boot_ci <- function(sc, B_ = B, seed = SEED) {
  est <- mean(sc)
  set.seed(seed)
  boot <- replicate(B_, mean(sc[sample.int(length(sc), replace = TRUE)]))
  unname(c(2 * est - quantile(boot, 0.975),    # lower bound
           2 * est - quantile(boot, 0.025)))   # upper bound
}

# One results row from a per-account score
summarise_score <- function(method, sc) {
  ci <- boot_ci(sc)
  data.frame(method = method, est = mean(sc), lo = ci[1], hi = ci[2])
}

# DML: cross-fitted AIPW. Each fold is scored by models fit on the other K - 1 folds.
cf_aipw <- function(d, f_z, K = 5) {
  n   <- nrow(d)
  fld <- sample(rep(seq_len(K), length.out = n))   # random fold label 1..K for each account
  s1 <- s0 <- rep(NA_real_, n)                    # filled fold by fold, by position
  for (k in seq_len(K)) {
    tst <- fld == k     # this fold: gets scored
    trn <- !tst         # other folds: used to fit the models

    m_pi <- bam(update(f_z, X ~ .),     family = binomial, data = d[trn, ], discrete = TRUE)
    m_mu <- bam(update(f_z, Y ~ X + .), family = binomial, data = d[trn, ], discrete = TRUE)

    p  <- clip01(predict(m_pi, newdata = d[tst, ], type = "response"))
    m1 <- predict(m_mu, newdata = transform(d[tst, ], X = 1), type = "response")
    m0 <- predict(m_mu, newdata = transform(d[tst, ], X = 0), type = "response")

    xt <- d$X[tst];  yt <- d$Y[tst]
    # The AIPW score split by arm; the ATE score is s1 - s0
    s1[tst] <- m1 + xt * (yt - m1) / p               
    s0[tst] <- m0 + (1 - xt) * (yt - m0) / (1 - p)   
  }
  list(s1 = s1, s0 = s0)
}

# All adjusted methods for ONE adjustment set (formula f_z). Returns one results row per method.
run_methods <- function(d, f_z) {
  x <- d$X
  y <- d$Y

  # Nuisance models (fit once, shared by IPW, outcome regression and AIPW)
  # Propensity: pi(Z) = P(X = 1 | Z) - each account's chance of getting the promo, given its covariates
  fit_pi <- bam(update(f_z, X ~ .), family = binomial, data = d, discrete = TRUE)
  pi     <- clip01(fitted(fit_pi))

  # Outcome: P(Y = 1 | X, Z). Predict every account twice:
  #   mu1 = chance of shipping if it got the promo, mu0 = the same account's chance if it didn't
  # (GAM fit with bam(): same model as gam(), built for large n; discrete = TRUE bins covariates for speed.
  #  k = 60/30 matches R/06 after gam.check showed k = 10/8 was too small.)
  fit_y <- bam(update(f_z, Y ~ X + .), family = binomial, data = d, discrete = TRUE)
  mu1   <- predict(fit_y, newdata = transform(d, X = 1), type = "response")
  mu0   <- predict(fit_y, newdata = transform(d, X = 0), type = "response")

  # Per-account scores
  # IPW: weight each account by 1 / P(the treatment it actually got)
  sc_ipw <- x * y / pi - (1 - x) * y / (1 - pi)

  # Outcome regression: the model's own "with promo minus without promo", per account
  sc_or <- mu1 - mu0

  # AIPW: outcome regression's guess, corrected by each account's actual result (IPW-weighted)
  #   score = (mu1 - mu0)                     <- outcome regression's guess
  #         + x * (y - mu1) / pi              <- treated: how wrong mu1 was, IPW-weighted
  #         - (1 - x) * (y - mu0) / (1 - pi)  <- control: same correction
  sc_aipw <- (mu1 - mu0) + x * (y - mu1) / pi - (1 - x) * (y - mu0) / (1 - pi)

  # DML: same AIPW score, but from cross-fitted models; CI from sd(score)/sqrt(n), no bootstrap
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

# load_blast() and build_d() are functions so R/12 can build another blast's cohort with identical code.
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
    Y         = as.integer(!is.na(raw$ts) & (raw$ts - raw$bs) / 86400 <= W), # shipped within W days of burst start (no account shipped before it)
    # Recency = days since the last CUSTOMER event (not a promo, not a catalog mailing), as in R/02, R/04,
    # R/06 and R/07. (d_last_event_nonpromo would count the mid-Nov catalog mailing as activity.)
    # Accounts with no customer event before the burst get days since approval, as in R/06.
    Recency   = ifelse(is.na(raw$d_last_event_customer), raw$days_since_appr, raw$d_last_event_customer)
  )
}

raw <- load_blast("2021-12-17")
d   <- build_d(raw, W)
stopifnot(nrow(d) == 141985, sum(d$X) == 87916, !anyNA(d))

# ---- 2. Estimates -------------------------------------------------------------------------

# TV (raw difference): treated ship rate minus control ship rate - no adjustment, so it is the
# same for every adjustment set and stays outside run_methods()
TV <- mean(d$Y[d$X == 1]) - mean(d$Y[d$X == 0])

# Run every adjusted method once per adjustment set (2 GAMs + 10 cross-fit GAMs each, ~40 s per set)
results <- do.call(rbind, lapply(names(adj_sets), function(nm) {
  cbind(set = nm, run_methods(d, adj_sets[[nm]]))
}))
results <- rbind(data.frame(set = "none", method = "TV (raw)", est = TV, lo = NA, hi = NA), results)

# ---- 3. Results ----------------------------------------------------------------------------

print(transform(results, est = pct(est), lo = pct(lo), hi = pct(hi)), row.names = FALSE)

# ---- 4. Save for the write-up (Overleaf) ---------------------------------------------------
# results/09_effects.csv        full-precision numbers (proportions), the source of truth
# results/09_effects_table.tex  booktabs table:         \input{results/09_effects_table}
# results/09_numbers.tex        one macro per number:   \input{results/09_numbers} in the preamble,
#                               then e.g. \dmlRecency{} pp, 95\% CI \dmlRecencyCI{}
# All .tex numbers are percentage points with 2 decimals. Rerun this script to refresh them.

dir.create("results", showWarnings = FALSE)
write.csv(results, "results/09_effects.csv", row.names = FALSE)

pp  <- function(v) gsub("-", "$-$", sprintf("%.2f", 100 * v), fixed = TRUE)   # proportion -> "0.32"
ci  <- function(lo, hi) ifelse(is.na(lo), "--", paste0("[", pp(lo), ", ", pp(hi), "]"))
gen <- "% Generated by R/09_effect_estimate.R - do not edit by hand; rerun the script instead."

# Table: one block per adjustment set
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

# Macros: \<method><Set>, \<method><Set>Lo, \<method><Set>Hi, \<method><Set>CI
# (LaTeX macro names can only contain letters, hence the short keys)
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
