# Out-of-sample check of the 12-17 outcome model on the 2022-02-01 mass blast
#
# Question: does the model we use for P(ship | X, Z) - fit on the 12-17 cohort - predict what actually
# happened to a different cohort, promoted 45 days later?
#   promoted 02-01 accounts:     mean predicted P(ship | X = 1, Z)  vs  observed ship rate
#   not-promoted 02-01 accounts: mean predicted P(ship | X = 0, Z)  vs  observed ship rate
#
# Why not compare directly with P(ship | do(promo)) = 1.97%? The 02-01 blast was not randomized: it reached
# 85% of eligible accounts but never activated ones, and favoured accounts already on the mailing / email
# lists (see the balance table printed below). Comparing like with like on Z avoids that selection.
#
# Window: the next mass blast (02-11) starts 10.54 days after 02-01, so both cohorts use W = 10.5 days
# here, and the 12-17 model is refit at that window. (The main analysis in R/09 uses W = 45.)
# Caveat: December (holidays) vs February; any gap can partly be seasonal.
# Needs: blasts / blast_cohort / blast_features rebuilt with both rows of sql/04 (run sql/04-06).

src <- readLines("R/09_effect_estimate.R")
eval(parse(text = src[1:(grep("^# ---- 2. Estimates", src) - 1)]))   # R/09 sections 0-1: settings, helpers, load_blast(), build_d()

W_CHECK <- 10.5
f_z     <- adj_sets$plus_recency

d_dec <- build_d(load_blast("2021-12-17"), W_CHECK)
d_feb <- build_d(load_blast("2022-02-01"), W_CHECK)
stopifnot(nrow(d_dec) == 141985, nrow(d_feb) == 103911, !anyNA(d_dec), !anyNA(d_feb))
d_feb_all <- d_feb

# ---- 1. How the 02-01 promo was targeted (why it is not a randomized comparison) -----------

smd <- function(v, t) (mean(v[t == 1]) - mean(v[t == 0])) / sqrt((var(v[t == 1]) + var(v[t == 0])) / 2)
bal <- data.frame(covariate = c("ApprDate", "Recency", "Engage", "ActPre", "Channel", "PriorDecl"),
                  SMD = sapply(d_feb[c("ApprDate", "Recency", "Engage", "ActPre", "Channel", "PriorDecl")], smd, t = d_feb$X))
cat(sprintf("02-01 cohort: %s accounts, %.1f%% promoted. Promoted vs not (SMD):\n",
            format(nrow(d_feb), big.mark = ","), 100 * mean(d_feb$X)))
print(transform(bal, SMD = round(SMD, 3)), row.names = FALSE)
cat(sprintf("Activated accounts promoted: %d of %d\n", sum(d_feb$X[d_feb$ActPre == 1]), sum(d_feb$ActPre)))

# Activated accounts were essentially never promoted on 02-01 (positivity fails), and the few that were
# are unusual (most of them shipped). The check therefore uses non-activated accounts only.
d_feb <- d_feb_all[d_feb_all$ActPre == 0, ]
cat(sprintf("Check uses the %s non-activated accounts (%.1f%% promoted)\n", format(nrow(d_feb), big.mark = ","), 100 * mean(d_feb$X)))

# ---- 2. Fit on 12-17, predict 02-01 --------------------------------------------------------

fit_dec <- bam(update(f_z, Y ~ X + .), family = binomial, data = d_dec, discrete = TRUE)

# Recency / ApprDate / Engage ranges should overlap, or predictions are extrapolations
rng <- function(v) sprintf("[%.1f, %.1f]", min(v), max(v))
for (v in c("ApprDate", "Recency", "Engage"))
  cat(sprintf("%-9s 12-17 %s   02-01 %s\n", v, rng(d_dec[[v]]), rng(d_feb[[v]])))

pred_feb <- predict(fit_dec, newdata = d_feb, type = "response")   # each account at its ACTUAL X

check_arm <- function(arm, label) {
  i   <- d_feb$X == arm
  obs <- mean(d_feb$Y[i]); n <- sum(i)
  se  <- sqrt(obs * (1 - obs) / n)
  data.frame(group = label, n = n, predicted = mean(pred_feb[i]), observed = obs,
             obs_lo = obs - 1.96 * se, obs_hi = obs + 1.96 * se, obs_over_pred = obs / mean(pred_feb[i]))
}
chk <- rbind(check_arm(1, "Promoted (X = 1)"), check_arm(0, "Not promoted (X = 0)"))

# In-sample reference: the same model on 12-17 itself (should match by construction)
pred_dec <- fitted(fit_dec)
ref <- data.frame(group = c("12-17 promoted (in sample)", "12-17 not promoted (in sample)"),
                  predicted = c(mean(pred_dec[d_dec$X == 1]), mean(pred_dec[d_dec$X == 0])),
                  observed  = c(mean(d_dec$Y[d_dec$X == 1]), mean(d_dec$Y[d_dec$X == 0])))

cat(sprintf("\nShipped within %.1f days: 12-17 model's prediction vs what happened\n", W_CHECK))
print(transform(chk, predicted = pct(predicted), observed = pct(observed), obs_lo = pct(obs_lo), obs_hi = pct(obs_hi),
                obs_over_pred = round(obs_over_pred, 2)), row.names = FALSE)
print(transform(ref, predicted = pct(predicted), observed = pct(observed)), row.names = FALSE)

# ---- 3. Calibration: promoted 02-01 accounts by predicted-risk quintile --------------------

prom <- d_feb$X == 1
q    <- cut(pred_feb[prom], quantile(pred_feb[prom], 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5))
cal  <- data.frame(quintile  = levels(q),
                   n         = as.vector(table(q)),
                   predicted = tapply(pred_feb[prom], q, mean),
                   observed  = tapply(d_feb$Y[prom], q, mean))
cat("\nCalibration, promoted 02-01 accounts (quintiles of predicted risk):\n")
print(transform(cal, predicted = pct(predicted), observed = pct(observed)), row.names = FALSE)

# ---- 4. Save for the write-up (Overleaf) ---------------------------------------------------

dir.create("results", showWarnings = FALSE)
write.csv(rbind(cbind(part = "check", chk[, c("group", "n", "predicted", "observed", "obs_lo", "obs_hi")]),
                cbind(part = "calibration", setNames(cal, c("group", "n", "predicted", "observed")), obs_lo = NA, obs_hi = NA)),
          "results/12_feb_check.csv", row.names = FALSE)

f2  <- function(v) sprintf("%.2f", 100 * v)   # proportion -> percent, 2 decimals
mac <- function(name, value) sprintf("\\newcommand{\\%s}{%s}", name, value)
writeLines(c("% Generated by R/12_feb_check.R - do not edit by hand; rerun the script instead.",
             mac("febWindow",      W_CHECK),
             mac("febNall",        format(nrow(d_feb_all), big.mark = ",")),
             mac("febN",           format(nrow(d_feb), big.mark = ",")),   # non-activated accounts used in the check
             mac("febPromotedPct", sprintf("%.1f", 100 * mean(d_feb$X))),
             mac("febPredPromo",   f2(chk$predicted[1])),
             mac("febObsPromo",    f2(chk$observed[1])),
             mac("febObsPromoCI",  sprintf("[%s, %s]", f2(chk$obs_lo[1]), f2(chk$obs_hi[1]))),
             mac("febPredNoPromo", f2(chk$predicted[2])),
             mac("febObsNoPromo",  f2(chk$observed[2])),
             mac("febObsNoPromoCI", sprintf("[%s, %s]", f2(chk$obs_lo[2]), f2(chk$obs_hi[2])))),
           "results/12_numbers.tex")
cat("\nSaved results/12_feb_check.csv, results/12_numbers.tex\n")
