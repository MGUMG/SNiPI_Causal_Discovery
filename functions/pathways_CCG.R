paths_of_graph <- function(g) {
  m  <- as_adjacency_matrix(g, sparse = FALSE)
  ap <- lapply(all_simple_paths(g, from = outcome, mode = "in"), rev)
  if (!length(ap)) return(NULL)
  chr   <- sapply(ap, function(p) paste(as_ids(p), collapse = " > "))
  nodes <- strsplit(chr, " > ")
  und <- function(p) {
    i <- p[-length(p)]; j <- p[-1]
    any(m[cbind(i, j)] == 1 & m[cbind(j, i)] == 1)
  }
  data.frame(source = sapply(nodes, `[`, 1),
             path   = chr,
             edges  = lengths(nodes) - 1,
             tier   = unname(tiers[sapply(nodes, `[`, 1)]),
             penultimate = sapply(nodes, function(p) p[length(p) - 1]),
             fully_directed = !sapply(nodes, und),
             row.names = NULL, stringsAsFactors = FALSE)
}

graph_descriptives <- function(g) {
  a  <- as_adjacency_matrix(g, sparse = FALSE)
  gu <- as_undirected(g, mode = "collapse")
  n_un  <- sum(a == 1 & t(a) == 1) / 2
  a_dir <- a * (t(a) == 0)
  c(density        = edge_density(gu),
    transitivity   = transitivity(gu),
    reciprocity    = reciprocity(g),
    diameter       = length(get_diameter(g, weights = NA)) - 1,
    avg_path_len   = mean_distance(g, weights = NA, unconnected = TRUE),
    articulation   = length(articulation_points(g)),
    n_edges        = ecount(gu),
    n_undirected   = n_un,
    max_degree     = max(igraph::degree(gu)),
    avg_outdegree  = mean(rowSums(a_dir)),
    avg_degree     = mean(igraph::degree(gu)),
    betw_undir     = 100 * mean(betweenness(g, directed = FALSE,
                                            normalized = TRUE, weights = NA)),
    betw_dir       = 100 * mean(betweenness(g, directed = TRUE,
                                            normalized = TRUE, weights = NA)),
    n_isolated     = sum(igraph::degree(gu) == 0))
}