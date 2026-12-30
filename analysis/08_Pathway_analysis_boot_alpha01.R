# ------------------------------------------------------------------------------
# Project: PRiSMA SNiP Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Pathway analysis, alpha = 0.01
#
# Input:   causalgraph01_noctx  
#          boot_adj_01_noctx    
#          eval_01_noctx        
#          tiers                
#
# Output:  desc_tab01   
# ------------------------------------------------------------------------------


boot_adj_01_noctx <-readRDS(here("data", "boot_adj_01_noctx.rds"))
causalgraph01_noctx <-readRDS(here("data", "causalgraph01_noctx.rds"))
eval_01_noctx <-readRDS(here("data", "eval_01_noctx.rds"))



outcome <- "overweight_obesity"
B <- length(boot_adj_01_noctx)

a_pe <- as(causalgraph01_noctx, "amat")
tiers <- setNames(tiers, rownames(a_pe))

to_igraph <- function(a)
  graph_from_adjacency_matrix(t((as.matrix(a) != 0) * 1), mode = "directed")

g_pe <- to_igraph(a_pe)
g_boot <- lapply(boot_adj_01_noctx, to_igraph)

source(here::here("functions", "pathways_CCG.R"))

d_pe   <- graph_descriptives(g_pe)
d_boot <- sapply(g_boot, graph_descriptives)

desc_tab01 <- data.frame(
  measure = names(d_pe),
  point   = round(d_pe, 3),
  median  = round(apply(d_boot, 1, median), 3),
  q1      = round(apply(d_boot, 1, quantile, .25), 3),
  q3      = round(apply(d_boot, 1, quantile, .75), 3),
  row.names = NULL
)


saveRDS(desc_tab01, file = here::here("data", "desc_tab01.rds"))
