# ------------------------------------------------------------------------------
# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Pathway analysis 
#
# Input:   causalgraph05_noctx  
#          boot_adj_05_noctx    
#          tiers                
#
# Output:  desc_tab
#
# ------------------------------------------------------------------------------

#load data
boot_adj_05_noctx <-readRDS(here("data", "boot_adj_05_noctx.rds"))
causalgraph05_noctx <-readRDS(here("data", "causalgraph05_noctx.rds"))

outcome <- "overweight_obesity"
B <- length(boot_adj_05_noctx)

a_pe <- as(causalgraph05_noctx, "amat")
tiers <- setNames(tiers, rownames(a_pe))

to_igraph <- function(a)
  graph_from_adjacency_matrix(t((as.matrix(a) != 0) * 1), mode = "directed")

g_pe <- to_igraph(a_pe)
g_boot <- lapply(boot_adj_05_noctx, to_igraph)


source(here::here("functions", "pathways_CCG.R"))

paths_pe <- paths_of_graph(g_pe)

paths_boot <- do.call(rbind, lapply(seq_len(B), function(b) {
  d <- paths_of_graph(g_boot[[b]])
  if (is.null(d)) return(NULL)
  cbind(replicate = b, d)
}))


d_pe <- graph_descriptives(g_pe)
d_boot <- sapply(g_boot, graph_descriptives)

desc_tab05 <- data.frame(
  measure = names(d_pe),
  point   = round(d_pe, 3),
  median  = round(apply(d_boot, 1, median), 3),
  q1      = round(apply(d_boot, 1, quantile, .25), 3),
  q3      = round(apply(d_boot, 1, quantile, .75), 3),
  row.names = NULL
)

saveRDS(desc_tab05, file = here::here("data", "desc_tab05.rds"))

