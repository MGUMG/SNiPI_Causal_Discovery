# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/12/11
#
# Purpose: Causal Graph for Manuskript, node labels
#
#
# Input:   data/causalgraph05_noctx.rds
#
# Output:  results/cg_plot05_labels, results/cg_plot05_labels2, results/cg_plot05_mb
# ------------------------------------------------------------------------------

causalgraph05_noctx <-readRDS(here("data", "causalgraph05_noctx.rds"))

node_labels <- c(
  overweight_obesity = "Overweight/\nobesity",
  II203PS  = "Normal Cerebral/\nRenal Ultrasound",
  II98DNH  = "Umbilical\nΔpH",
  IV302WH  = "High Maternal\nEducation",
  II202NH  = "Neonatal\nHypoglycemia",
  II214GD  = "Gestational\nDiabetes",
  II100EV  = "Advanced\nNeonatal Care",
  II64PP   = "Suspect\nPlacenta",
  II90GS   = "Newborn Sex",
  IV1VB    = "Birth Preparation\nClass",
  IV31RA   = "Smoking\nHistory",
  II202NHB = "Neonatal\nHyperbilirubinemia",
  II220GT  = "Gestational\nAge",
  II93GG   = "Birth Weight",
  II6ALT   = "Maternal Age",
  II250GWG = "Gestational\nWeight Gain",
  II240MB  = "Pre-pregnancy\nBMI",
  II211MS  = "Maternal\nHypothyroidism",
  II68AM   = "Amniocentesis",
  II99BE   = "Base Excess",
  II81AK   = "Non-singleton\nPregnancy"
)

amat <- as(causalgraph05_noctx, "amat")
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
lay$x <- unname(x_pos[names(node_labels)[match(lay$name, node_labels)]]) 
bluePal <- colorRampPalette(c("#DEEBF7", "#08306B"))(8)
by_tier <- sapply(as.character(1:8),
                  function(t) list(fill = bluePal[as.integer(t)]),
                  simplify = FALSE)
tier_labels <- c("Preconceptional\nPeriod", " ",
                 "Pregnancy Period", " ", "Predelivery\nPeriod",
                 "Delivery Room", "Postnatal Period", "Childhood/\nAdolescent")

align_tiers <- function(p) { 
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

grey_edge <- list(col = "grey", lty = 7, fill = "grey")
by_edge <- list()
by_edge[[node_labels[["II240MB"]]]] <- setNames(list(grey_edge), node_labels[["overweight_obesity"]])
by_edge[[node_labels[["IV1VB"]]]] <- setNames(list(grey_edge),node_labels[["overweight_obesity"]])
by_edge[[node_labels[["IV302WH"]]]] <- setNames(list(grey_edge), node_labels[["overweight_obesity"]])



cg_plot05_labels <- plot(
  cg,
  layout     = lay,
  main       = "",
  node_style = list(size = 1),
  edge_style = list(by_edge = by_edge),
  tier_style = list(boxes = TRUE, labels = tier_labels, by_tier = by_tier)
)
cg_plot05_labels <- align_tiers(cg_plot05_labels)


png(filename = here::here("results", "cg_plot05_labels.png"),
    units = "cm", width = 30, height = 40, res = 300)
print(cg_plot05_labels)
dev.off()

grDevices::cairo_pdf(filename = here::here("results", "cg_plot05_labels.pdf"),
                     width = 30 / 2.54, height = 40 / 2.54)
print(cg_plot05_labels)
dev.off()


red_edge <- list(col = "red", lty = 7, fill = "red")
by_edge2 <- list()
by_edge2[[node_labels[["II240MB"]]]] <- setNames(list(red_edge), node_labels[["overweight_obesity"]])
by_edge2[[node_labels[["IV1VB"]]]] <- setNames(list(red_edge), node_labels[["overweight_obesity"]])
by_edge2[[node_labels[["IV302WH"]]]] <- setNames(list(red_edge, red_edge),
                                                 unname(node_labels[c("overweight_obesity", "IV1VB")]))
by_edge2[[node_labels[["II90GS"]]]] <- setNames(list(grey_edge), node_labels[["II250GWG"]])

cg_plot05_labels2 <- plot(
  cg,
  layout     = lay,
  main       = "",
  node_style = list(size = 1),
  edge_style = list(by_edge = by_edge2),
  tier_style = list(boxes = TRUE, labels = tier_labels, by_tier = by_tier)
)
cg_plot05_labels2 <- align_tiers(cg_plot05_labels2)

png(filename = here::here("results", "cg_plot05_labels2.png"),
    units = "cm", width = 35, height = 40, res = 300)
print(cg_plot05_labels2)
dev.off()

grDevices::cairo_pdf(filename = here::here("results", "cg_plot05_labels2.pdf"),
                     width = 30 / 2.54, height = 40 / 2.54)
print(cg_plot05_labels2)
dev.off()


mb_nodes <-c(caugi::markov_blanket(cg, nodes = node_labels[["overweight_obesity"]]),
              node_labels[["overweight_obesity"]])
cg_mb <- caugi::subgraph(cg, nodes = mb_nodes)
mb_tiers <- sort(unique(tiers[mb_nodes]))
lay_mb <- caugi_layout_tiered(cg_mb, setNames(match(tiers[mb_nodes], mb_tiers), mb_nodes),
                              orientation = "row")

cg_plot05_mb <- plot(
  cg_mb,
  layout     = lay_mb,
  main       = "",
  node_style = list(size = 1),
  tier_style = list(boxes = TRUE, labels = c("Preconceptional Period", "Pregnancy Period", "Childhood/Adolescent"),
                    by_tier = setNames(by_tier[as.character(mb_tiers)], seq_along(mb_tiers)))
)

mb_grob <- cg_plot05_mb@grob
mb_lab <- paste0("tier_label_", seq_along(mb_tiers))
lab_x <- max(do.call(grid::unit.c, lapply(mb_lab, function(l)
  grid::getGrob(mb_grob, grid::gPath("caugi.graph", l))$x)))
for (l in mb_lab) mb_grob <- grid::editGrob(mb_grob, grid::gPath("caugi.graph", l), x = lab_x)
cg_plot05_mb@grob <- mb_grob


png(filename = here::here("results", "cg_plot05_mb.png"),
    units = "cm", width = 20, height = 14, res = 300)
print(cg_plot05_mb)
dev.off()
