# Simplified DAG for the main text (Assumed Causal Model section), drawn in a plain academic style.
# The full DAG (R/02_dag.R, figures/07_dag.png) stays in the appendix: its detailed arrows are what
# R/04_ci_tests.R tests. This figure only groups nodes that share the same arrows:
#   Z = account history = the adjustment set {ActPre, ApprDate, Channel, Engage, PriorDecl, PromoHist, Recency}
#   M = post-blast mediators = {Order, ActPost} (caused by the blast; never adjusted for)
#   U = one node for all unobserved factors (credit risk, purchase intent, targeting rule)
#   PreApp is left out (it only points into Z). The catalog mailing (C) is left out of the main figure
#   (it only points into X and its parents are in Z); SPEC <- "mailed" draws the appendix v2 version with C -> Y.
# Conventions: boxed node = adjusted for (conditioned on); dashed node and arrows = unobserved.
# Run from the repo root. Needs: ggplot2 (dagitty optional, only for the adjustment-set check).
# Outputs: figures/07b_dag_simple(.png/.pdf); the PDF is vector, best for LaTeX.
# Notation follows the report: X = treatment, Y = outcome.

library(ggplot2)

if (!exists("SPEC")) SPEC <- "main"
stopifnot(SPEC %in% c("main", "mailed"))
SFX <- if (SPEC == "mailed") "_v2" else ""
show_key <- TRUE   # FALSE = letters only (define the letters in the LaTeX caption instead)

# ---- Graph -------------------------------------------------------------------
edges <- c("Z -> X", "X -> M", "M -> Y",             # straight, left to right
           "X -> Y", "Z -> M", "Z -> Y",             # drawn as arcs above the line
           "U -> Z", "U -> X", "U -> M", "U -> Y",   # dashed, from below
           if (SPEC == "mailed") c("Z -> C", "C -> X", "C -> Y"))

# Sanity check: with U there is no valid back-door set; without U the set is {Z} (main) or {C, Z} (v2)
if (requireNamespace("dagitty", quietly = TRUE)) {
  mk <- function(ed, lat) {
    g <- dagitty::dagitty(paste0("dag {\n", paste(ed, collapse = "\n"), "\n}"))
    dagitty::exposures(g) <- "X"; dagitty::outcomes(g) <- "Y"
    if (lat) dagitty::latents(g) <- "U"
    g
  }
  cat("Adjustment sets with U (expect none):\n");        print(dagitty::adjustmentSets(mk(edges, TRUE)))
  cat("Adjustment sets without U (expect { Z } / { C, Z }):\n")
  print(dagitty::adjustmentSets(mk(edges[!grepl("^U ", edges)], FALSE)))
}

# ---- Layout (edit to move nodes) ---------------------------------------------
nodes <- data.frame(
  name  = c("Z", "X", "M", "Y", "U", "C"),
  x     = c(0.0, 1.8, 3.6, 5.4, 2.7, 0.9),
  y     = c(0.0, 0.0, 0.0, 0.0, -1.7, -1.7),
  shape = c("box", "circle", "circle", "circle", "dashed", "box"),
  stringsAsFactors = FALSE
)
if (SPEC == "mailed") nodes$x[nodes$name == "U"] <- 3.6   # make room for C below
key <- data.frame(
  name = c("Z", "X", "M", "Y", "U", "C"),
  text = c("Account history (adjustment set)", "Blast promotion", "Post-blast mediators",
           "Order shipped within 45 days", "Unobserved factors", "Catalog mailing")
)
used <- unique(unlist(strsplit(edges, " -> ")))
nodes <- nodes[nodes$name %in% used, ]
key   <- key[key$name %in% used, ]
r <- 0.30                                    # node radius / half-width

# node outlines: circles, boxes (adjusted), dashed circle (unobserved)
outline <- do.call(rbind, lapply(seq_len(nrow(nodes)), function(i) {
  n <- nodes[i, ]
  if (n$shape == "box") {
    data.frame(name = n$name, x = n$x + r * c(-1, 1, 1, -1), y = n$y + r * c(-1, -1, 1, 1), lt = "solid")
  } else {
    t <- seq(0, 2 * pi, length.out = 120)
    data.frame(name = n$name, x = n$x + r * cos(t), y = n$y + r * sin(t),
               lt = if (n$shape == "dashed") "dashed" else "solid")
  }
}))

# point where a ray from the node centre (direction ux, uy) leaves the node, plus a small gap
exit_pt <- function(n, ux, uy, gap = 0.05) {
  k <- if (n$shape == "box") r / max(abs(ux), abs(uy)) else r
  c(n$x + ux * (k + gap), n$y + uy * (k + gap))
}
arc_height <- c("X -> Y" = 0.42, "Z -> M" = 0.42, "Z -> Y" = 0.62)   # arcs: how high above the line
e <- do.call(rbind, lapply(edges, function(s) {
  p <- strsplit(s, " -> ")[[1]]
  a <- nodes[nodes$name == p[1], ]; b <- nodes[nodes$name == p[2], ]
  arc <- s %in% names(arc_height)
  if (arc) {
    ang <- if (s == "Z -> Y") 88 else 50                  # leave from the top, steeper for the outer arc
    st <- exit_pt(a, cos(ang * pi / 180), sin(ang * pi / 180))
    en <- exit_pt(b, -cos(ang * pi / 180), sin(ang * pi / 180), gap = 0.07)
    # curvature that gives the requested height for this chord length
    cv <- -2 * arc_height[[s]] / sqrt((en[1] - st[1])^2 + (en[2] - st[2])^2) * 1.6
  } else {
    d <- sqrt((b$x - a$x)^2 + (b$y - a$y)^2); ux <- (b$x - a$x) / d; uy <- (b$y - a$y) / d
    st <- exit_pt(a, ux, uy); en <- exit_pt(b, -ux, -uy, gap = 0.07); cv <- 0
  }
  data.frame(edge = s, sx = st[1], sy = st[2], ex = en[1], ey = en[2], arc = arc, cv = cv,
             lt = if (p[1] == "U") "dashed" else "solid")
}))

arr <- arrow(length = unit(0.15, "cm"), angle = 22, type = "closed")
ink <- "black"
p <- ggplot() +
  geom_segment(data = e[!e$arc, ], aes(x = sx, y = sy, xend = ex, yend = ey, linetype = lt),
               arrow = arr, linewidth = 0.45, color = ink, linejoin = "mitre")
for (i in which(e$arc)) {   # geom_curve takes one curvature per layer
  p <- p + geom_curve(data = e[i, ], aes(x = sx, y = sy, xend = ex, yend = ey),
                      curvature = e$cv[i], ncp = 30, arrow = arr, linewidth = 0.45, color = ink)
}
p <- p +
  geom_polygon(data = outline, aes(x = x, y = y, group = name, linetype = lt),
               fill = "white", color = ink, linewidth = 0.5) +
  geom_text(data = nodes, aes(x = x, y = y, label = name), family = "serif",
            fontface = "italic", size = 5.5) +
  scale_linetype_identity() +
  theme_void(base_family = "serif") +
  theme(plot.margin = margin(8, 8, 8, 8))

if (show_key) {
  kx <- max(nodes$x) + 0.95
  ky <- 1.05 - 0.38 * (seq_len(nrow(key)) - 1)
  p <- p +
    annotate("text", x = kx, y = ky, label = key$name, family = "serif", fontface = "italic",
             size = 4, hjust = 0) +
    annotate("text", x = kx + 0.32, y = ky, label = key$text, family = "serif", size = 3.4, hjust = 0) +
    annotate("text", x = kx, y = min(ky) - 0.5, hjust = 0, vjust = 1, family = "serif", size = 3,
             lineheight = 1.05, color = "grey20",
             label = "Boxed: adjusted for.\nDashed: unobserved.")
}
# fixed drawing area so nothing is cut off (widen xlim/ylim if you move nodes)
x_right <- if (show_key) max(nodes$x) + 4.4 else max(nodes$x) + 0.5
p <- p + coord_fixed(xlim = c(-0.45, x_right), ylim = c(-2.1, 1.75), expand = FALSE)
print(p)
dir.create("figures", showWarnings = FALSE)
w <- 3.85 * (x_right + 0.45) / 3.85 * 0.95; h <- 3.85 * 0.95   # keeps the 1:1 aspect ratio
ggsave(paste0("figures/07b_dag_simple", SFX, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
ggsave(paste0("figures/07b_dag_simple", SFX, ".pdf"), p, width = w, height = h, bg = "white")
