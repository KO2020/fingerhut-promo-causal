# Decision tree: what determines who got the 2021-12-17 blast promo?
# Needs sql/06_blast_features.sql built into project.duckdb (see sql/README.md), and the
# packages DBI, duckdb, rpart, rpart.plot.
# Build the table once (restart R first; one writer at a time):
#   drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = FALSE); con <- DBI::dbConnect(drv)
#   DBI::dbExecute(con, paste(readLines("sql/06_blast_features.sql"), collapse = "\n"))
#   DBI::dbDisconnect(con, shutdown = TRUE)
# Run this script from the repo root.

library(DBI)
library(duckdb)
library(rpart)
library(rpart.plot)

drv <- duckdb::duckdb(dbdir = "project.duckdb", read_only = TRUE)
con <- DBI::dbConnect(drv)
d <- DBI::dbGetQuery(con, "select * from blast_features where blast_id = '2021-12-17'")
DBI::dbDisconnect(con, shutdown = TRUE)

# ---- 1. Prepare -----------------------------------------------------------------------
d$treated <- factor(d$treated, levels = c(FALSE, TRUE), labels = c("control", "promo"))
d$had_prior_promo <- as.integer(d$had_prior_promo)
d$appr_channel <- factor(d$appr_channel)
d$blast_id <- NULL
d$account_id <- NULL
# Recency columns (d_last_*) are NA when the event never happened; rpart handles NAs.
cat("Accounts:", nrow(d), "  share who got the promo:", round(mean(d$treated == "promo"), 3), "\n")

auc <- function(score, y) {            # y: logical (TRUE = promo). Rank-based AUC.
  r <- rank(score); n1 <- sum(y); n0 <- length(y) - n1
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
fit_tree <- function(data, depth) {
  rpart(treated ~ ., data = data, method = "class",
        control = rpart.control(maxdepth = depth, minbucket = 800, cp = 0, xval = 0),
        model = TRUE)
}

# ---- 2. How well can a tree of each depth predict it? (70/30 split) -----------------------
set.seed(2)
test_rows <- sample(nrow(d), round(0.3 * nrow(d)))
train <- d[-test_rows, ]
test  <- d[test_rows, ]
for (depth in c(3, 5)) {
  t <- fit_tree(train, depth)
  p <- predict(t, test, type = "prob")[, "promo"]
  cat("Depth", depth, ": test AUC =", round(auc(p, test$treated == "promo"), 3), "\n")
}

# ---- 3. Refit on all accounts to read and plot the rules -------------------------------------
dir.create("figures", showWarnings = FALSE)
for (depth in c(3, 5)) {
  t <- fit_tree(d, depth)
  cat("\n=== Depth", depth, "tree on all accounts ===\n")
  cat("Variable importance:\n"); print(round(head(sort(t$variable.importance, decreasing = TRUE), 8), 1))
  cat("\nRules (each line = one group of accounts; 'cover' = % of accounts):\n")
  print(rpart.rules(t, cover = TRUE, style = "tall", roundint = FALSE))

  # How "rule-like" is it? Share of accounts in groups that are almost all promo or almost all control
  y <- as.integer(d$treated == "promo")
  leaf_rate <- tapply(y, t$where, mean)
  leaf_n    <- tapply(y, t$where, length)
  pure <- leaf_rate < 0.10 | leaf_rate > 0.90
  cat("Share of accounts in near-pure groups (<10% or >90% promo):",
      round(100 * sum(leaf_n[pure]) / sum(leaf_n), 1), "%\n")

  draw_tree <- function() {
    rpart.plot(t, type = 4, extra = 106, under = TRUE, fallen.leaves = TRUE, cex = 0.7, roundint = FALSE,
               main = sprintf("Who got the 12-17 blast promo? (depth %d; leaf = share promo, %% of accounts)", depth))
  }
  draw_tree()                                   # show in the Plots pane
  png(sprintf("figures/08_tree_depth%d.png", depth), width = 1600, height = 1000, res = 130)
  draw_tree()                                   # and save to figures/
  dev.off()
}
