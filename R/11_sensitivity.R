# Sensitivity of the 12-17 promo effect to unobserved confounding (Lecture 10)
# Risk ratio, E-value, and leave-one-covariate-out benchmarks. Reuses sections 0-1 of R/09.

src <- readLines("R/09_effect_estimate.R")
eval(parse(text = src[1:(grep("^# ---- 2. Estimates", src) - 1)]))

# E-value: minimum risk ratio an unmeasured confounder would need with both X and Y to explain away rr
evalue <- function(rr) {
  rr <- ifelse(rr < 1, 1 / rr, rr)
  rr + sqrt(rr * (rr - 1))
}

# ---- 1. Risk ratio and E-value -------------------------------------------------------------

set.seed(SEED)
out <- cf_aipw(d, adj_sets$plus_recency)

p1 <- mean(out$s1)   # P(ship | do(promo))
p0 <- mean(out$s0)   # P(ship | do(no promo))
RR <- p1 / p0
E  <- evalue(RR)

# CI for RR: delta method on the log scale
se_log <- sd(out$s1 / p1 - out$s0 / p0) / sqrt(nrow(d))
RR_lo  <- exp(log(RR) - 1.96 * se_log)
RR_hi  <- exp(log(RR) + 1.96 * se_log)

# E-value for the CI bound closest to 1 (1 if the CI includes 1)
E_ci <- if (RR > 1) { if (RR_lo > 1) evalue(RR_lo) else 1 } else { if (RR_hi < 1) evalue(RR_hi) else 1 }

cat(sprintf("P1 = %.2f%%, P0 = %.2f%%, RR = %.3f [%.3f, %.3f], E-value = %.2f (point), %.2f (CI)\n",
            100 * p1, 100 * p0, RR, RR_lo, RR_hi, E, E_ci))

# ---- 2. Benchmarks: binary versions of the covariates --------------------------------------
# Benchmarks need binary covariates. Cut points were fixed on substantive grounds before
# looking at benchmark results.

bin_covs <- list(
  # Active in the last 14 days
  Recent14 = function(d) as.integer(d$Recency <= 14),
  # Approved within 30 days of the blast (where the promotion rate drops from ~88% to ~60%)
  New30    = function(d) as.integer(d$ApprDate <= 30),
  # Any browse / cart / checkout event (27% of accounts have none)
  Shopped  = function(d) as.integer(d$Engage > 0),
  # Any promo before the blast (same as blast_features.had_prior_promo)
  HadPromo = function(d) as.integer(as.integer(as.character(d$PromoHist)) >= 1),
  # Already binary
  ActPre    = function(d) d$ActPre,
  Channel   = function(d) d$Channel,
  PriorDecl = function(d) d$PriorDecl
)

split_summary <- function(b) {
  data.frame(share_1      = mean(b),
             promoted_1   = mean(d$X[b == 1]), promoted_0 = mean(d$X[b == 0]),
             ship_ctrl_1  = mean(d$Y[b == 1 & d$X == 0]),
             ship_ctrl_0  = mean(d$Y[b == 0 & d$X == 0]))
}
splits <- do.call(rbind, lapply(names(bin_covs), function(nm) cbind(covariate = nm, split_summary(bin_covs[[nm]](d)))))
cat("\nBinary splits used for benchmarking:\n")
print(transform(splits, share_1 = pct(share_1, 0), promoted_1 = pct(promoted_1, 1), promoted_0 = pct(promoted_0, 1),
                ship_ctrl_1 = pct(ship_ctrl_1), ship_ctrl_0 = pct(ship_ctrl_0)), row.names = FALSE)

# ---- 3. Benchmarks: leave one covariate out ------------------------------------------------
# For each binary B, given the other covariates:
#   RR_XZ = association of B with the promo, RR_ZY = association of B with shipping
#   Bias factor Bf = RR_XZ * RR_ZY / (RR_XZ + RR_ZY - 1)
#   Adjusted lower bound = RR / Bf; adjusted CI lower limit = RR_lo / Bf (above 1 = not explained away)
# Models are fit once on all accounts (not cross-fitted).

# Term each binary replaces in the adjustment set (must match adj_sets$plus_recency text exactly)
own_term <- c(
  Recent14  = "s(Recency, k = 30)",
  New30     = "s(ApprDate, k = 60)",
  Shopped   = "s(Engage, k = 5)",
  HadPromo  = "PromoHist",
  ActPre    = "ActPre",
  Channel   = "Channel",
  PriorDecl = "PriorDecl"
)
f_full <- adj_sets$plus_recency
stopifnot(all(own_term %in% attr(terms(f_full), "term.labels")))

# Benchmark for one binary covariate
bench_one <- function(nm) {
  d_b     <- transform(d, B = bin_covs[[nm]](d))
  f_other <- update(f_full, as.formula(paste("~ . -", own_term[[nm]])))  # drop the covariate's own term

  # B vs promo: P(B = 1 | X, others) at X = 1 and X = 0
  m_xz  <- bam(update(f_other, B ~ X + .), family = binomial, data = d_b, discrete = TRUE)
  q1    <- mean(predict(m_xz, transform(d_b, X = 1), type = "response"))
  q0    <- mean(predict(m_xz, transform(d_b, X = 0), type = "response"))
  RR_XZ <- max(q1 / q0, (1 - q1) / (1 - q0))

  # B vs shipping: P(Y = 1 | X, B, others) at B = 1 and B = 0, for each X
  m_zy  <- bam(update(f_other, Y ~ X + B + .), family = binomial, data = d_b, discrete = TRUE)
  py    <- function(x, b) mean(predict(m_zy, transform(d_b, X = x, B = b), type = "response"))
  rr_x1 <- py(1, 1) / py(1, 0)
  rr_x0 <- py(0, 1) / py(0, 0)
  RR_ZY <- max(rr_x1, rr_x0, 1 / rr_x1, 1 / rr_x0)

  Bf <- RR_XZ * RR_ZY / (RR_XZ + RR_ZY - 1)
  data.frame(covariate = nm, RR_XZ = RR_XZ, RR_ZY = RR_ZY, bias_factor = Bf,
             RR_adj = RR / Bf, RR_lo_adj = RR_lo / Bf)
}

bench <- do.call(rbind, lapply(names(bin_covs), bench_one))
bench <- bench[order(-bench$bias_factor), ]

cat(sprintf("\nBenchmarks (RR = %.3f [%.3f, %.3f]; E-value %.2f point, %.2f CI):\n", RR, RR_lo, RR_hi, E, E_ci))
print(transform(bench, RR_XZ = round(RR_XZ, 2), RR_ZY = round(RR_ZY, 2), bias_factor = round(bias_factor, 3),
                RR_adj = round(RR_adj, 3), RR_lo_adj = round(RR_lo_adj, 3)), row.names = FALSE)

# ---- 4. Save for the write-up ------------------------------------------------------------
# results/11_benchmarks.csv, results/11_benchmarks_table.tex, results/11_numbers.tex

dir.create("results", showWarnings = FALSE)
write.csv(bench, "results/11_benchmarks.csv", row.names = FALSE)

f2  <- function(v) sprintf("%.2f", v)
f3  <- function(v) sprintf("%.3f", v)
gen <- "% Generated by R/11_sensitivity.R - do not edit by hand; rerun the script instead."
mac <- function(name, value) sprintf("\\newcommand{\\%s}{%s}", name, value)

# Benchmark table
cov_label <- c(Recent14  = "Active in last 14 days",      New30    = "Approved within 30 days",
               Shopped   = "Any shopping activity",       HadPromo = "Any promo before the blast",
               ActPre    = "Activated before the blast",  Channel  = "Applied by phone",
               PriorDecl = "Prior declined order")
tab <- c(gen,
         "\\begin{tabular}{lrrrr}", "\\toprule",
         "Hidden covariate & $RR_{XZ}$ & $RR_{ZY}$ & Adjusted lower bound & Adjusted CI lower limit \\\\", "\\midrule",
         sprintf("%s & %s & %s & %s & %s \\\\", cov_label[bench$covariate], f2(bench$RR_XZ), f2(bench$RR_ZY),
                 f3(bench$RR_adj), f3(bench$RR_lo_adj)),
         "\\bottomrule", "\\end{tabular}")
writeLines(tab, "results/11_benchmarks_table.tex")

# Macros
nums <- c(gen,
          mac("pDoPromo",   f2(100 * p1)),          # P(ship | do(promo)), %
          mac("pDoNoPromo", f2(100 * p0)),          # P(ship | do(no promo)), %
          mac("rrMain",     f3(RR)),
          mac("rrMainLo",   f3(RR_lo)),
          mac("rrMainHi",   f3(RR_hi)),
          mac("rrMainCI",   sprintf("[%s, %s]", f3(RR_lo), f3(RR_hi))),
          mac("evalPoint",  f2(E)),                 # E-value for the point estimate
          mac("evalCI",     f2(E_ci)),              # E-value for the CI bound closest to 1
          mac("benchN",       nrow(bench)),
          mac("benchNbelow",  sum(bench$RR_lo_adj < 1)),          # benchmarks with adjusted CI lower limit < 1
          mac("benchNboundBelow", sum(bench$RR_adj < 1)),         # benchmarks with adjusted lower bound < 1
          mac("benchRRadjMin", f2(min(bench$RR_adj))),
          mac("benchRRadjMax", f2(max(bench$RR_adj))))
writeLines(nums, "results/11_numbers.tex")

cat("\nSaved results/11_benchmarks.csv, results/11_benchmarks_table.tex, results/11_numbers.tex\n")
