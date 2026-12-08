# Testing the independence statements implied by the DAG (pre-treatment variables only).
# Class methods: Lecture 2 (testable implications) + Week 2 vignette
#   - discrete variables: chi-square (marginal, or within each stratum of the conditioning variable)
#   - continuous / mixed: regress each variable on the conditioning set with a GAM, then test whether the
#     residuals are still dependent (HSIC with a permutation p-value)
# Statements involving A, Y, Order or ActPost are NOT here (they need the treatment/outcome; later step).
# Needs blast_features (sql/06). Packages: DBI, duckdb, mgcv. Run from the repo root.

library(DBI)
library(duckdb)
library(mgcv)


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

set.seed(420)
N_HSIC <- 2500    # subsample size for HSIC (n x n matrices)
N_REPS <- 3       # HSIC is run on this many random subsamples; the median p-value is reported
B_PERM <- 100     # permutations per subsample for the HSIC p-value

# ---- 1. Data: one column per DAG node ------------------------------------------------------
drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE)
con <- DBI::dbConnect(drv)
raw <- DBI::dbGetQuery(con, "select * from blast_features where blast_id = '2021-12-17'")
DBI::dbDisconnect(con, shutdown = TRUE)

d <- data.frame(
  ActPre  = as.integer(raw$n_account_activation > 0),              # already activated at the burst
  ApprDate = raw$days_since_appr,                                   # days since approval
  Channel = as.integer(raw$appr_channel == "phone"),                # 1 = phone, 0 = web
  Engage  = log1p(raw$n_browse_products + raw$n_view_cart + raw$n_add_to_cart + raw$n_begin_checkout),
  PriorDecl = as.integer(raw$n_prior_declines > 0),
  PreApp  = as.integer(raw$n_preapp_3rd_party > 0),
  PromoHist = factor(pmin(raw$n_promo_days, 4)),                    # distinct promo days, capped at 4+
  Recency = ifelse(is.na(raw$d_last_event_customer), raw$days_since_appr, raw$d_last_event_customer),  # days since last customer event
  Mailed  = as.integer(raw$n_catalog_mail > 0)                      # got the mid-Nov 2021 catalog mailing
)
cat("Accounts with no customer event before the burst (recency set to days since approval):",
    sum(is.na(raw$d_last_event_customer)), "\n")
d <- d[!is.na(raw$appr_channel) & raw$appr_channel %in% c("web", "phone"), ]
cat("Accounts:", nrow(d), "\n"); print(table(d$PromoHist)); print(colMeans(sapply(d, as.numeric)))

# ---- 2. Helpers --------------------------------------------------------------------------------
is_disc <- function(x) is.factor(x) || length(unique(x)) <= 6
num <- function(x) if (is.factor(x)) as.numeric(as.character(x)) else as.numeric(x)

# chi-square, marginal or stratified by z (sum of the strata statistics and df). Effect size: Cramer's V.
chisq_test <- function(x, y, strata = NULL) {
  groups <- if (is.null(strata)) list(seq_along(x)) else split(seq_along(x), strata, drop = TRUE)
  stat <- 0; df <- 0; vsum <- 0; nsum <- 0
  for (idx in groups) {
    tab <- table(x[idx], y[idx])
    if (nrow(tab) < 2 || ncol(tab) < 2 || sum(tab) < 50) next
    ct <- suppressWarnings(chisq.test(tab, correct = FALSE))
    stat <- stat + unname(ct$statistic); df <- df + unname(ct$parameter)
    vsum <- vsum + sum(tab) * sqrt(unname(ct$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
    nsum <- nsum + sum(tab)
  }
  list(stat = stat, p = pchisq(stat, df, lower.tail = FALSE), effect = vsum / nsum, method = "chi-square")
}

# residuals of v after a GAM on the conditioning variables zs
resid_on <- function(v, data, zs) {
  rhs <- sapply(zs, function(z) if (is.numeric(data[[z]]) && length(unique(data[[z]])) > 6)
                paste0("s(", z, ", k = 5)") else z)
  dat <- data; dat$v <- v
  fam <- if (all(v %in% c(0, 1))) binomial() else gaussian()
  residuals(mgcv::gam(as.formula(paste("v ~", paste(rhs, collapse = " + "))), family = fam, data = dat),
            type = "response")
}

# HSIC with Gaussian kernels (bandwidth = median squared distance), permutation p-value
hsic_perm <- function(a, b, B = B_PERM) {
  n <- length(a)
  gram <- function(v) { D2 <- as.matrix(dist(v))^2; exp(-D2 / median(D2[D2 > 0])) }
  K <- gram(a); L <- gram(b)
  Kc <- sweep(sweep(K, 1, rowMeans(K)), 2, colMeans(K)) + mean(K)
  stat <- sum(Kc * L) / n^2
  perm <- replicate(B, { i <- sample(n); sum(Kc * L[i, i]) / n^2 })
  list(stat = stat, p = (1 + sum(perm >= stat)) / (B + 1))
}

ci_test <- function(x, y, z = NULL, data = d) {
  # Two discrete variables: chi-square within strata of the conditioning variables. A continuous conditioning
  # variable (ApprDate, Engage) is cut into 10 equal-count bins first. (Residual + HSIC is NOT used for two binary
  # variables: a binary residual y - p-hat still depends on the covariates through p-hat, which gives false alarms.)
  if (is_disc(data[[x]]) && is_disc(data[[y]])) {
    strata <- if (is.null(z)) NULL else interaction(lapply(z, function(v) {
      if (is_disc(data[[v]])) data[[v]] else cut(data[[v]], unique(quantile(data[[v]], 0:10 / 10)), include.lowest = TRUE)
    }), drop = TRUE)
    r <- chisq_test(data[[x]], data[[y]], strata); r$n <- nrow(data); return(r)
  }
  # Residuals and the effect size use ALL accounts (stable, even for rare groups such as phone applicants);
  # only the HSIC p-value needs a subsample because it builds an n x n matrix.
  rx <- if (is.null(z)) num(data[[x]]) else resid_on(num(data[[x]]), data, z)
  ry <- if (is.null(z)) num(data[[y]]) else resid_on(num(data[[y]]), data, z)
  effect <- suppressWarnings(cor(rx, ry))   # Pearson correlation of the residuals = partial correlation
  ps <- replicate(N_REPS, { i <- sample(nrow(data), min(N_HSIC, nrow(data))); hsic_perm(rx[i], ry[i])$p })
  list(stat = NA, p = median(ps), effect = effect, method = paste0("HSIC (median of ", N_REPS, ")"), n = nrow(data))
}

# ---- 3. The statements --------------------------------------------------------------------------
# Taken from the DAG: R/02_dag.R writes every implied independence to results/dag_statements.csv
# (run R/02_dag.R first). Only statements among pre-treatment variables are tested here;
# those involving A, Y, Order or ActPost come in later steps.
stm <- read.csv(paste0("results/dag_statements", SFX, ".csv"), stringsAsFactors = FALSE)
stm$z[is.na(stm$z)] <- ""
pre <- c("ApprDate", "Channel", "Engage", "PreApp", "PriorDecl", "PromoHist", "ActPre", "Recency", "Mailed")
vars_of <- function(i) c(stm$x[i], stm$y[i], if (nzchar(stm$z[i])) strsplit(stm$z[i], ",")[[1]])
is_pre <- sapply(seq_len(nrow(stm)), function(i) all(vars_of(i) %in% pre))
cat(sum(is_pre), "of", nrow(stm), "implied statements are among pre-treatment variables; the other",
    sum(!is_pre), "involve A, Y, Order or ActPost (later steps).\n")
tests <- lapply(which(is_pre), function(i) c(stm$x[i], stm$y[i], stm$z[i]))

# Reference rows: pairs that ARE connected by an arrow in the DAG (should come out clearly dependent).
# They show what "dependent" looks like in this data, to judge the size of any rejection above.
edges <- list(
  c("ApprDate", "PromoHist", ""), c("PromoHist", "Engage", ""), c("PreApp", "PromoHist", ""),
  c("Channel", "PromoHist", ""), c("ApprDate", "Engage", ""),
  c("Channel", "ActPre", ""), c("PromoHist", "ActPre", ""),
  c("ApprDate", "Recency", ""), c("ApprDate", "Mailed", "")      # arrows added Dec 7 (recency / mailing nodes)
)

# With B permutations the smallest possible HSIC p-value is 1/(B+1); show it as "<" rather than a number
p_txt <- function(r) {
  if (is.na(r$p)) return(NA_character_)
  if (grepl("HSIC", r$method) && r$p <= 1 / (B_PERM + 1) + 1e-9) return(paste0("<", signif(1 / (B_PERM + 1), 2)))
  format(signif(r$p, 3))
}

run <- function(lst, group) {
  do.call(rbind, lapply(lst, function(t) {
    z <- if (t[3] == "") NULL else strsplit(t[3], ",")[[1]]
    r <- tryCatch(ci_test(t[1], t[2], z), error = function(e) list(stat = NA, p = NA, effect = NA, method = conditionMessage(e), n = NA))
    data.frame(group = group, statement = paste0(t[1], " _||_ ", t[2], if (!is.null(z)) paste0(" | ", t[3]) else ""),
               method = r$method, n = r$n, p = p_txt(r), effect = round(r$effect, 3))
  }))
}
res <- rbind(run(tests, "implied by DAG"), run(edges, "arrow in DAG"))
print(res, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(res, paste0("results/04_ci_tests", SFX, ".csv"), row.names = FALSE)
# effect = Cramer's V (chi-square rows) or Pearson correlation of residuals (HSIC rows).
# Read the effect column, not only p: with ~142,000 accounts the chi-square p-values will be tiny for almost anything.
