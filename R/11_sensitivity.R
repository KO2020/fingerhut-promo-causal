# Sensitivity of the 12-17 promo effect to unobserved confounding (Lecture 10 vignette, section 1)
# How strong would an unobserved confounder U have to be to explain away the effect estimate?
# Methods: risk ratio (RR) and E-value for a binary outcome.
# Reuses settings, helpers and data from R/09.

src <- readLines("R/09_effect_estimate.R")
eval(parse(text = src[1:(grep("^# ---- 2. Estimates", src) - 1)]))   # sections 0-1 of R/09: settings, helpers, data

# E-value: the risk ratio U would need with BOTH the promo and shipping (beyond Z) to explain away rr.
# For rr < 1 the formula is applied to 1/rr.
evalue <- function(rr) {
  rr <- ifelse(rr < 1, 1 / rr, rr)
  rr + sqrt(rr * (rr - 1))
}

# ---- 1. Risk ratio and E-value -------------------------------------------------------------

set.seed(SEED)
out <- cf_aipw(d, adj_sets$plus_recency)   # cross-fitted AIPW scores, split by arm

p1 <- mean(out$s1)   # P(ship | do(promo))
p0 <- mean(out$s0)   # P(ship | do(no promo))
RR <- p1 / p0
E  <- evalue(RR)

# CI for RR: delta method on the log scale. Each account's contribution to log(RR) is
# s1/p1 - s0/p0, so SE(log RR) = sd(that) / sqrt(n); exponentiate the bounds back.
se_log <- sd(out$s1 / p1 - out$s0 / p0) / sqrt(nrow(d))
RR_lo  <- exp(log(RR) - 1.96 * se_log)
RR_hi  <- exp(log(RR) + 1.96 * se_log)

# E-value for the CI: use the bound closest to 1; if the CI already includes 1, it is 1
E_ci <- if (RR > 1) { if (RR_lo > 1) evalue(RR_lo) else 1 } else { if (RR_hi < 1) evalue(RR_hi) else 1 }

cat(sprintf("P1 = %.2f%%, P0 = %.2f%%, RR = %.3f [%.3f, %.3f], E-value = %.2f (point), %.2f (CI)\n",
            100 * p1, 100 * p0, RR, RR_lo, RR_hi, E, E_ci))

# ---- 2. Benchmarks: binary versions of the covariates --------------------------------------
# The vignette's benchmark (section 1.2) needs binary covariates. ActPre, Channel and PriorDecl
# already are; the others are split at a cut chosen for what it MEANS, fixed before looking at
# any benchmark result (choosing the cut that makes a covariate look strongest or weakest would
# rig the comparison). The summary table below only checks that each split is not degenerate.

bin_covs <- list(
  # Recency: active in the last two weeks (<= 14 days since last customer event).
  # Natural "recently engaged" definition; matches the 0-7 / 7-14 day bands in the recency doc.
  Recent14 = function(d) as.integer(d$Recency <= 14),
  # ApprDate: approved within the last month (<= 30 days before the blast). "New account" definition;
  # also where the steep part ends (88% promoted at 17-24 days, ~60% by 31-38). Median (45) avoided:
  # no business meaning and it sits beside the irregular 45-52 day bump.
  New30    = function(d) as.integer(d$ApprDate <= 30),
  # Engage: any shopping activity (>= 1 browse / cart / checkout event) vs none (27% of accounts).
  # Zero is a qualitatively distinct group; same logic as the log scale used in the model.
  # Not "heavy shopper" (11+): that cut was not chosen because it would be picked for strength.
  Shopped  = function(d) as.integer(d$Engage > 0),
  # PromoHist: any promo before the blast (>= 1 promo day) vs none. Same definition as
  # blast_features.had_prior_promo (Layla's SQL). Expected to be a weak benchmark: the promotion
  # rate on 12-17 is ~68% for both 0 and 1 prior days.
  HadPromo = function(d) as.integer(as.integer(as.character(d$PromoHist)) >= 1),
  # Already binary in the adjustment set
  ActPre    = function(d) d$ActPre,
  Channel   = function(d) d$Channel,
  PriorDecl = function(d) d$PriorDecl
)

split_summary <- function(b) {
  data.frame(share_1      = mean(b),                          # share of accounts with b = 1
             promoted_1   = mean(d$X[b == 1]), promoted_0 = mean(d$X[b == 0]),
             ship_ctrl_1  = mean(d$Y[b == 1 & d$X == 0]),
             ship_ctrl_0  = mean(d$Y[b == 0 & d$X == 0]))
}
splits <- do.call(rbind, lapply(names(bin_covs), function(nm) cbind(covariate = nm, split_summary(bin_covs[[nm]](d)))))
cat("\nBinary splits used for benchmarking:\n")
print(transform(splits, share_1 = pct(share_1, 0), promoted_1 = pct(promoted_1, 1), promoted_0 = pct(promoted_0, 1),
                ship_ctrl_1 = pct(ship_ctrl_1), ship_ctrl_0 = pct(ship_ctrl_0)), row.names = FALSE)

# ---- 3. Benchmarks: leave one covariate out (vignette section 1.2) -------------------------
# For each binary B, pretend it was never measured and ask how strong a confounder it would be,
# conditional on the OTHER covariates:
#   RR_XZ: how much more (or less) common B is among promoted accounts   P(B | X = 1) vs P(B | X = 0)
#   RR_ZY: how much B changes shipping, holding the promo fixed          P(Y | B = 1) vs P(Y | B = 0)
#   Bias factor Bf = RR_XZ * RR_ZY / (RR_XZ + RR_ZY - 1).
#   Adjusted lower bound = RR / Bf: the vignette's quantity (TRR * inverse_bias), the smallest the
#     true RR could be with a hidden confounder as strong as B. Above 1 -> B could not explain the effect away.
#   Adjusted CI lower limit = RR_lo / Bf: our addition, the same bias factor applied to the lower end of
#     the RR confidence interval. Above 1 -> B could not explain the effect's significance away.
# Simplification vs the vignette: models are fit once on all accounts, not cross-fitted. These are
# heuristic benchmarks, not the estimate itself.

# Step 1: the term each binary replaces in the adjustment set (must match adj_sets$plus_recency exactly;
# update() removes terms by their text). Without removing it, the continuous version would stay in the
# model and the binary one would add almost nothing.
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
stopifnot(all(own_term %in% attr(terms(f_full), "term.labels")))   # every term really is in the set

# Step 2: the benchmark for one binary covariate
bench_one <- function(nm) {
  d_b     <- transform(d, B = bin_covs[[nm]](d))                         # add the binary as column B
  f_other <- update(f_full, as.formula(paste("~ . -", own_term[[nm]])))  # adjustment set without its own term

  # Link to the promo: P(B = 1 | X, others), averaged with X set to 1 and to 0
  m_xz  <- bam(update(f_other, B ~ X + .), family = binomial, data = d_b, discrete = TRUE)
  q1    <- mean(predict(m_xz, transform(d_b, X = 1), type = "response"))
  q0    <- mean(predict(m_xz, transform(d_b, X = 0), type = "response"))
  RR_XZ <- max(q1 / q0, (1 - q1) / (1 - q0))         # larger of the B = 1 and B = 0 ratios

  # Link to shipping: P(Y = 1 | X, B, others), averaged with B set to 1 and to 0, at X = 1 and X = 0
  m_zy  <- bam(update(f_other, Y ~ X + B + .), family = binomial, data = d_b, discrete = TRUE)
  py    <- function(x, b) mean(predict(m_zy, transform(d_b, X = x, B = b), type = "response"))
  rr_x1 <- py(1, 1) / py(1, 0)
  rr_x0 <- py(0, 1) / py(0, 0)
  RR_ZY <- max(rr_x1, rr_x0, 1 / rr_x1, 1 / rr_x0)    # strongest effect, in either direction

  Bf <- RR_XZ * RR_ZY / (RR_XZ + RR_ZY - 1)
  data.frame(covariate = nm, RR_XZ = RR_XZ, RR_ZY = RR_ZY, bias_factor = Bf,
             RR_adj = RR / Bf, RR_lo_adj = RR_lo / Bf)
}

bench <- do.call(rbind, lapply(names(bin_covs), bench_one))
bench <- bench[order(-bench$bias_factor), ]

cat(sprintf("\nBenchmarks (RR = %.3f [%.3f, %.3f]; E-value %.2f point, %.2f CI):\n", RR, RR_lo, RR_hi, E, E_ci))
print(transform(bench, RR_XZ = round(RR_XZ, 2), RR_ZY = round(RR_ZY, 2), bias_factor = round(bias_factor, 3),
                RR_adj = round(RR_adj, 3), RR_lo_adj = round(RR_lo_adj, 3)), row.names = FALSE)

# ---- 4. Save for the write-up (Overleaf) ---------------------------------------------------
# results/11_benchmarks.csv        full-precision benchmark table
# results/11_benchmarks_table.tex  booktabs table:        \input{results/11_benchmarks_table}
# results/11_numbers.tex           one macro per number:  \input{results/11_numbers} in the preamble
# Rerun this script to refresh them.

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
          mac("benchN",       nrow(bench)),                       # number of benchmark covariates
          mac("benchNbelow",  sum(bench$RR_lo_adj < 1)),          # how many push the CI lower limit below 1
          mac("benchNboundBelow", sum(bench$RR_adj < 1)),         # how many push the vignette's adjusted lower bound below 1
          mac("benchRRadjMin", f2(min(bench$RR_adj))),            # vignette's adjusted lower bound, smallest
          mac("benchRRadjMax", f2(max(bench$RR_adj))))            # ... and largest
writeLines(nums, "results/11_numbers.tex")

cat("\nSaved results/11_benchmarks.csv, results/11_benchmarks_table.tex, results/11_numbers.tex\n")
