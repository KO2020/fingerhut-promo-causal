# Draw and check the causal DAG for the 2021-12-17 blast analysis.
# Run from the repo root. Needs: dagitty, ggdag, ggplot2
#   install.packages(c("dagitty", "ggdag"))

library(dagitty)
library(ggdag)
library(ggplot2)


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

# ---- 1. The assumed causal structure -------------------------------------------------
# A = got the blast promo (treatment)     Y = order shipped within W days (outcome)
# U = unobserved (credit risk, intent, marketing segment, ...)

# Switches for arrows you are unsure about (TRUE = draw the arrow)
channel_direct_to_Y <- TRUE   # channel affects shipping directly (not only via U)
preapp_direct_to_A  <- FALSE  # 3rd-party pre-application affects the blast directly
apprdate_to_engage  <- TRUE   # approval date affects engagement (older accounts have had longer to build up events)
channel_to_promohist <- TRUE  # phone and web applicants get promos differently (R/04 test, Dec 6)
channel_to_engage   <- TRUE   # phone applicants do less on the website (R/04: residual correlation -0.14)
preapp_to_engage    <- TRUE   # 3rd-party pre-application affects engagement (small residual dependence in R/04)
apprdate_to_actpre  <- TRUE   # older accounts have had longer to activate (same exposure-time reason as ApprDate -> Engage)
include_order       <- TRUE   # add "Order placed" as a mediator (A -> Order -> Y). It happens AFTER
                              # the blast, so it must never be adjusted for (see section 4)
# Links where cause and effect run both ways over time. A DAG cannot contain a loop, so pick ONE per link:
#   "latent"      shared unobserved cause, no direction claimed (a feedback loop over time is usually drawn like this)
#   "to_engage"   the first variable affects Engage     "from_engage"  Engage affects the first variable
#   "none"        no link
# Recency (Katya's idea, split in two on Dec 7 after R/10 catalog check):
#   Recency = days since the last CUSTOMER event (not a promo, not a catalog mailing)
#   Mailed  = got the single mid-Nov 2021 catalog mailing (n_catalog_mail > 0): Fingerhut's own marketing contact
include_recency     <- TRUE   # PRIMARY DAG. FALSE = the earlier DAG without recency (sensitivity comparison)
include_mailed      <- TRUE   # mailing node (needs include_recency or stands alone; edges below)
mailed_to_Y         <- (SPEC == "mailed")  # Dec 7: no sign Mailed affects shipping (R/07: OR ~0.9, p = 0.37 in controls; ActPost OR 1.00). TRUE = old version
mailed_shared_cause <- TRUE   # Mailed shares a cause with PromoHist, ActPre and Engage (R/04: Engage _||_ Mailed r = -0.17; R/04 + band table: mailed accounts have ~2x the promo days,
                              # unmailed older accounts are ~20% already activated; both mailing and blast seem to target by the same rule)
promohist_to_recency <- TRUE # Dec 7: earlier promos prompt later customer activity (R/04: PromoHist _||_ Recency | ApprDate, residual r = -0.20)
apprdate_to_mailed  <- TRUE   # accounts approved after the mailing could not be mailed
link_recency_engage   <- "latent"   # Recency <-> Engage (same feedback logic as ActPre / PriorDecl)
link_actpre_engage    <- "latent"   # ActPre   <-> Engage
link_priordecl_engage <- "latent"   # PriorDecl <-> Engage
# Channel and PreApp are linked (R/04: Cramer's V 0.04). Pre-applications come BEFORE the application, so by timing
# the default is PreApp -> Channel. Options: "preapp_to_channel", "channel_to_preapp", "latent", "none"
link_channel_preapp   <- "preapp_to_channel"
include_activation  <- TRUE   # account activation, split by timing: ActPre = already activated at the
                              # burst (pre-treatment, a confounder); ActPost = activated afterwards
                              # (a mediator on the way to shipping, never adjusted for)

link_edges <- function(a, b, how, latent_name) {
  switch(how,
         latent      = c(paste(latent_name, "->", a), paste(latent_name, "->", b)),
         to_engage   = paste(a, "->", b),
         from_engage = paste(b, "->", a),
         none        = NULL,
         stop("link must be one of: latent, to_engage, from_engage, none"))
}
latent_nodes <- c("U", "L_ActEng", "L_DeclEng", "L_ChanPre", "L_RecEng", "L_Mail")   # nodes that are never observed

edges <- c(
  "A -> Y",                                    # the effect we want
  "Channel -> A",
  "U -> Channel",                              # channel as a proxy of U: A <- Channel <- U -> Y
  "ApprDate -> A", "ApprDate -> Y", "ApprDate -> PromoHist",
  "PromoHist -> A", "PromoHist -> Y", "PromoHist -> Engage",
  "Engage -> A", "Engage -> Y",
  "PriorDecl -> A", "PriorDecl -> Y",
  "PreApp -> PromoHist",
  "U -> A", "U -> Y",
  if (channel_direct_to_Y) "Channel -> Y",
  if (preapp_direct_to_A)  "PreApp -> A",
  if (apprdate_to_engage)  "ApprDate -> Engage",
  if (channel_to_promohist) "Channel -> PromoHist",
  if (channel_to_engage)   "Channel -> Engage",
  if (preapp_to_engage)    "PreApp -> Engage",
  switch(link_channel_preapp,
         preapp_to_channel = "PreApp -> Channel", channel_to_preapp = "Channel -> PreApp",
         latent = c("L_ChanPre -> Channel", "L_ChanPre -> PreApp"), none = NULL,
         stop("link_channel_preapp must be preapp_to_channel, channel_to_preapp, latent or none")),
  link_edges("PriorDecl", "Engage", link_priordecl_engage, "L_DeclEng"),
  if (include_recency) c("Recency -> A", "Recency -> Y", "ApprDate -> Recency",
                         if (promohist_to_recency) "PromoHist -> Recency",
                         link_edges("Recency", "Engage", link_recency_engage, "L_RecEng")),
  if (include_mailed)  c("Mailed -> A", if (mailed_to_Y) "Mailed -> Y", if (apprdate_to_mailed) "ApprDate -> Mailed",
                         if (mailed_shared_cause) c("L_Mail -> Mailed", "L_Mail -> PromoHist", "L_Mail -> ActPre", "L_Mail -> Engage")),
  if (include_order) c("A -> Order", "Order -> Y", "ApprDate -> Order", "Engage -> Order", "U -> Order"),
  if (include_activation) c("PromoHist -> ActPre", "Channel -> ActPre", "ActPre -> A", "ActPre -> Y",
                            "ActPre -> ActPost", "A -> ActPost", "ActPost -> Y", if (include_order) "Order -> ActPost",
                            if (apprdate_to_actpre) "ApprDate -> ActPre",
                            link_edges("ActPre", "Engage", link_actpre_engage, "L_ActEng"))
)

labels <- c(A = "Blast promo", Y = "Shipped", U = "Unobserved\n(U)",
            Channel = "Application\nchannel", ApprDate = "Approval\ndate",
            PromoHist = "Promo\nhistory", Engage = "Engagement",
            PriorDecl = "Prior\ndecline", PreApp = "3rd-party\npre-app",
            Order = "Order\nplaced", ActPre = "Activated\nbefore blast",
            ActPost = "Activation\nafter blast",
            Recency = "Customer\nrecency", Mailed = "Catalog\nmailing",
            L_RecEng = "Shared\ncause", L_Mail = "Shared\ncause", L_ActEng = "Shared\ncause", L_DeclEng = "Shared\ncause", L_ChanPre = "Shared\ncause")

coords <- list(
  x = c(U = 2.5, ApprDate = 0, Channel = 0, PriorDecl = 0, PreApp = 0,
        PromoHist = 1.6, Engage = 1.6, A = 3.3, Y = 5, Order = 4.15,
        ActPre = 1.6, ActPost = 4.15, Recency = 1.6, Mailed = 0.8, L_RecEng = 2.4, L_Mail = 0.8, L_ActEng = 2.4, L_DeclEng = 0.8, L_ChanPre = 0.8),
  y = c(U = 3.2, ApprDate = 2.4, Channel = 1.2, PriorDecl = 0, PreApp = -1.2,
        PromoHist = -0.6, Engage = -1.8, A = 0.6, Y = 0.6, Order = -1.0,
        ActPre = 1.5, ActPost = 2.0, Recency = -2.8, Mailed = 3.0, L_RecEng = -2.3, L_Mail = 1.6, L_ActEng = -0.2, L_DeclEng = -0.4, L_ChanPre = -0.9)
)

# ---- 2. Build the graph (with U, and a copy without U) --------------------------------
make_dag <- function(edges) {
  g <- dagitty(paste0("dag {\n", paste(edges, collapse = "\n"), "\n}"))
  exposures(g) <- "A"
  outcomes(g)  <- "Y"
  lat <- intersect(latent_nodes, names(g))
  if (length(lat) > 0) latents(g) <- lat
  coordinates(g) <- lapply(coords, function(v) v[names(v) %in% names(g)])
  g
}
g     <- make_dag(edges)
g_noU <- make_dag(edges[!grepl("\\bU\\b", edges, perl = TRUE)])

# ---- 3. Plot ---------------------------------------------------------------------------
plot_dag <- function(g, title) {
  td <- tidy_dagitty(g)
  nm <- as.character(td$data$name)
  td$data$label <- labels[nm]
  td$data$kind  <- ifelse(nm %in% latent_nodes, "unobserved",
                   ifelse(nm %in% c("A", "Y"), "treatment / outcome",
                   ifelse(nm %in% c("Order", "ActPost"), "after the blast (do not adjust)", "observed, pre-treatment")))
  ggplot(td, aes(x = x, y = y, xend = xend, yend = yend)) +
    geom_dag_edges() +
    geom_dag_point(aes(color = kind), size = 20) +
    geom_dag_text(aes(label = label), color = "black", size = 2.6) +
    scale_color_manual(values = c("unobserved" = "#d9d9d9",
                                  "treatment / outcome" = "#f4b183",
                                  "after the blast (do not adjust)" = "#c5e0b4",
                                  "observed, pre-treatment" = "#9dc3e6")) +
    labs(title = title, color = NULL) +
    theme_dag(legend.position = "bottom")
}
p <- plot_dag(g, "Assumed DAG: 2021-12-17 blast promo -> order shipped")
print(p)
dir.create("figures", showWarnings = FALSE)
ggsave(paste0("figures/07_dag", SFX, ".png"), p, width = 10, height = 6, dpi = 150, bg = "white")

# ---- 4. What does the graph imply? -------------------------------------------------------
cat("\n== Paths between A and Y with nothing adjusted (TRUE = open) ==\n")
pp <- paths(g)
print(data.frame(path = pp$paths, open = pp$open))

report_sets <- function(g, label) {
  s <- adjustmentSets(g, type = "minimal")
  cat("\n== Minimal back-door adjustment sets:", label, "==\n")
  if (length(s) == 0) cat("  None: no set of observed variables blocks every back-door path.\n") else print(s)
}
report_sets(g,     "U in the graph")
report_sets(g_noU, "pretending U does not exist (ignorability given the observed variables)")

post <- intersect(c("Order", "ActPost"), names(g))          # caused by the blast: never adjust for these
obs <- setdiff(names(g), c("A", "Y", latent_nodes, post))
cat("\nAdjust for ALL observed variables; every back-door path blocked?  with U:",
    isAdjustmentSet(g, obs), "  without U:", isAdjustmentSet(g_noU, obs), "\n")
if (length(post) > 0) {
  # These are caused by the blast, so a valid back-door set can never contain them.
  cat("Adding", paste(post, collapse = " + "), "to that set is still a valid back-door set?  with U:",
      isAdjustmentSet(g, c(obs, post)), "  without U:", isAdjustmentSet(g_noU, c(obs, post)), "\n")
}

cat("\n== Testable implications: independences among the observed variables ==\n")
ci <- tryCatch(impliedConditionalIndependencies(g),
               error = function(e) { message("Could not compute with U in the graph: ", conditionMessage(e)); NULL })
if (!is.null(ci)) {
  print(ci)
  # Save the statements (full variable names) so R/04_ci_tests.R tests exactly what this DAG implies.
  stm <- do.call(rbind, lapply(ci, function(s) data.frame(
    x = paste(s$X, collapse = ","), y = paste(s$Y, collapse = ","), z = paste(s$Z, collapse = ","))))
  dir.create("results", showWarnings = FALSE)
  write.csv(stm, paste0("results/dag_statements", SFX, ".csv"), row.names = FALSE)
  cat("\nSaved", nrow(stm), "statements to", paste0("results/dag_statements", SFX, ".csv"), "\n")
}
# To test them against the data: localTests(g, data = <data frame of the observed variables>)
# (needs the variables as columns; see sql/06_blast_features.sql for the pre-burst ones).
