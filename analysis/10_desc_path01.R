# ------------------------------------------------------------------------------
# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Pathway analysis descriptives alpha 0.01
#
# Input:   desc_tab01, eval_01_noctx,original_adj_01_noctx
#
# Output:  table_gt01
# ------------------------------------------------------------------------------


#load data
desc_tab01 <-readRDS(here("data", "desc_tab01.rds"))
eval_01_noctx <-readRDS(here("data", "eval_01_noctx.rds"))
original_adj_01_noctx <-readRDS(here("data", "original_adj_01_noctx.rds"))



ev_01   <- eval_01_noctx
B       <- ev_01$B_success
outcome <- "overweight_obesity"

g_pe <- graph_from_adjacency_matrix(
  t((as.matrix(original_adj_01_noctx) != 0) * 1), mode = "directed")

source(here::here("functions", "helpers_desc2.R"))

perf <- ev_01$performance
f1   <- 2 * perf$precision * perf$recall / (perf$precision + perf$recall)

sk <- ev_01$edge_freq_skel
dr <- ev_01$edge_freq_dir
sk_v <- sk[upper.tri(sk)];      sk_v <- sk_v[sk_v > 0]
dr_v <- dr[row(dr) != col(dr)]; dr_v <- dr_v[dr_v > 0]

n_sk50 <- sum(sk_v > 0.5)
n_dr50 <- sum(dr_v > 0.5)

n_par_pe <- sum(original_adj_01_noctx[outcome, ] != 0 &
                  original_adj_01_noctx[, outcome] == 0)

rows <- rbind(
  `Number of edges`             = from_desc("n_edges",       0),
  `Number of undirected edges`  = from_desc("n_undirected",  0),
  `Avg. degree`                 = from_desc("avg_degree",    1),
  `Max. degree`                 = from_desc("max_degree",    0),
  `Avg. shortest path length`   = from_desc("avg_path_len",  1),
  `Diameter (edges)`            = from_desc("diameter",      0),
  `Articulation points`         = from_desc("articulation",  0),
  `Isolated nodes`              = from_desc("n_isolated",    0),
  `Hamming distance`            = c(NA, fmt_mi(ev_01$hd_values,  0)),
  `Structural Hamming distance` = c(NA, fmt_mi(ev_01$shd_values, 0)),
  `Recall (%)`                  = c(NA, fmt_mi(100 * perf$recall,    0)),
  `Precision (%)`               = c(NA, fmt_mi(100 * perf$precision, 0)),
  `F1 (%)`                      = c(NA, fmt_mi(100 * f1,             0)),
  `Skeleton edge frequency (%)` = c(NA, fmt_mi(100 * sk_v, 0)),
  `Directed edge frequency (%)` = c(NA, fmt_mi(100 * dr_v, 0)),
  `Skeleton edges > 50%`        = c(NA, fmt_pt(n_sk50, 0)),
  `Directed edges > 50%`        = c(NA, fmt_pt(n_dr50, 0)),
  `Parents of the outcome`      = c(fmt_pt(n_par_pe, 0),
                                    fmt_pt(sum(ev_01$parent_freq), 0))
)

tab <- data.frame(characteristic = rownames(rows),
                  val.main = rows[, 1], avg.boot = rows[, 2],
                  row.names = NULL, stringsAsFactors = FALSE)

# --- footnote content ---------------------------------------------------------
gu        <- as_undirected(g_pe, mode = "collapse")
diam_pe   <- names(get_diameter(g_pe, weights = NA))
neighb_pe <- V(gu)$name[igraph::degree(gu) == max(igraph::degree(gu))]
artic_pe  <- V(g_pe)$name[articulation_points(g_pe)]
iso_pe    <- V(gu)$name[igraph::degree(gu) == 0]
par_stab  <- names(sort(ev_01$parent_freq[ev_01$parent_freq > 0.5], decreasing = TRUE))

# --- tables --------------------------------------------------------------------
table_gt01 <- gt(tab) %>%
  cols_label(characteristic = md("**Characteristics**"),
             val.main       = md("**Main**"),
             avg.boot       = md("**Bootstrap**")) %>%
  cols_align(align = "left", columns = c("val.main", "avg.boot")) %>%
  sub_missing(columns = "val.main", missing_text = "\u2013") %>%
  tab_footnote(footnote  = paste(neighb_pe, collapse = ", "),
               locations = cells_body(columns = 2, rows = 4)) %>%
  tab_footnote(footnote  = paste(diam_pe, collapse = " > "),
               locations = cells_body(columns = 2, rows = 6)) %>%
  tab_footnote(footnote  = paste(artic_pe, collapse = ", "),
               locations = cells_body(columns = 2, rows = 7)) %>%
  tab_footnote(footnote  = paste(iso_pe, collapse = ", "),
               locations = cells_body(columns = 2, rows = 8)) %>%
  tab_footnote(footnote  = paste(par_stab, collapse = ", "),
               locations = cells_body(columns = 3, rows = 18)) %>%
  tab_source_note(md(paste(
    "###",
    sprintf("###.", B),
    "###",
    "###",
    "###",
    "###",
    "###")))

gtsave(table_gt01, filename = here::here("results", "table_net01.rtf"))
