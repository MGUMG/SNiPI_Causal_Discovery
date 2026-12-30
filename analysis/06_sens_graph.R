# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Causal Graph for alpha 0.01
#
#
# Input:   data/causalgraph01_noctx.rds
#
# Output:  results/cg_plot01
# ------------------------------------------------------------------------------

causalgraph01_noctx <-readRDS(here("data", "causalgraph01_noctx.rds"))

node_labels <- c(
  overweight_obesity = "Overweight/\nobesity",
  II203PS  = "Normal cerebral/\nrenal ultrasound",
  II98DNH  = "Umbilical\nΔpH",
  IV302WH  = "High maternal\neducation",
  II202NH  = "Neonatal\nhypoglycemia",
  II214GD  = "Gestational\ndiabetes",
  II100EV  = "Advanced\nneonatal care",
  II64PP   = "Suspect\nplacenta",
  II90GS   = "Newborn sex",
  IV1VB    = "Birth preparation\nclass",
  IV31RA   = "Smoking\nhistory",
  II202NHB = "Neonatal\nhyperbilirubinemia",
  II220GT  = "Gestational\nage",
  II93GG   = "Birth weight",
  II6ALT   = "Maternal age",
  II250GWG = "Gestational\nweight gain",
  II240MB  = "Pre-pregnancy\nBMI",
  II211MS  = "Maternal\nhypothyroidism",
  II68AM   = "Amniocentesis",
  II99BE   = "Base excess",
  II81AK   = "Non-singleton\npregnancy"
)

amat <- as(causalgraph01_noctx, "amat")
amat <- t(unclass(amat))
vars <- rownames(amat)
dimnames(amat) <- list(unname(node_labels[vars]), unname(node_labels[vars]))

cg <- as_caugi(amat, class = "PDAG", collapse = TRUE)
tiers <- c(8, 7, 6, 1, 7, 3, 6, 5, 4, 4, 2, 7, 5, 5, 2, 3, 1, 2, 3, 6, 4)
names(tiers) <- unname(node_labels[vars])

lay <- caugi_layout_tiered(cg, tiers, orientation = "row")
x_pos <- c(II240MB = 0.2, IV302WH = 0.8,
           IV31RA = 0, II6ALT = 0.4, II211MS = 1,
           II214GD = 0, II250GWG = 0.4, II68AM = 1,
           II90GS = 0.1, II81AK = 0.5, IV1VB = 0.9,
           II64PP = 0.2, II220GT = 0.6, II93GG = 1,
           II98DNH = 0, II99BE = 0.4, II100EV = 1,
           II203PS = 0, II202NHB = 0.4, II202NH = 0.8,
           overweight_obesity = 0.6)
lay$x <- unname(x_pos[names(node_labels)[match(lay$name, node_labels)]])  # no hidden edges

bluePal <- colorRampPalette(c("#DEEBF7", "#08306B"))(8)
by_tier <- sapply(as.character(1:8),
                  function(t) list(fill = bluePal[as.integer(t)]),
                  simplify = FALSE)
tier_labels <- c("Preconceptional\nPeriod", " ",
                 "Pregnancy Period", " ", "Predelivery\nPeriod",
                 "Delivery Room", "Postnatal Period", "Childhood/\nAdolescent")

grey_edge <- list(col = "grey", lty = 2, fill = "grey")
by_edge <- list()
by_edge[[node_labels[["II240MB"]]]] <- setNames(list(grey_edge), node_labels[["overweight_obesity"]])
by_edge[[node_labels[["IV1VB"]]]] <- setNames(list(grey_edge), node_labels[["overweight_obesity"]])
by_edge[[node_labels[["IV302WH"]]]] <- setNames(list(grey_edge), node_labels[["overweight_obesity"]])


cg_plot01 <- plot(
  cg,
  layout     = lay,
  main       = "",
  node_style = list(size = 1),
  edge_style = list(by_edge = by_edge),
  tier_style = list(boxes = TRUE, labels = tier_labels, by_tier = by_tier)
)

align_tiers <- function(p) {  # equal tier boxes
  g <- p@grob
  box <- paste0("tier_box_", seq_along(tier_labels))
  lab <- paste0("tier_label_", seq_along(tier_labels))
  gr <- function(n) grid::getGrob(g, grid::gPath("caugi.graph", n))
  x0 <- min(do.call(grid::unit.c, lapply(box, function(b) gr(b)$x)))
  x1 <- max(do.call(grid::unit.c, lapply(box, function(b) gr(b)$x + gr(b)$width)))
  for (b in box) g <- grid::editGrob(g, grid::gPath("caugi.graph", b), x = x0, width = x1 - x0)
  for (l in lab) g <- grid::editGrob(g, grid::gPath("caugi.graph", l), x = x1 + grid::unit(3, "mm"))
  p@grob <- g
  p
}
cg_plot01 <- align_tiers(cg_plot01)

png(filename = here::here("results", "cg_plot01.png"),
    units = "cm", width = 30, height = 40, res = 300)
print(cg_plot01)
dev.off()
