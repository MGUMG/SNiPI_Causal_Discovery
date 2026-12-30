evaluate_bootstrap <- function(boot_adj_list_alpha,
                               original_adj_alpha,
                               label) {
  
  B_success <- length(boot_adj_list_alpha)
  p         <- nrow(original_adj_alpha)
  
  to_graph <- function(a) {
    m <- t(a != 0)
    dimnames(m) <- dimnames(original_adj_alpha)
    as(m, "graphNEL")
  }
  g_orig <- to_graph(original_adj_alpha)
  
  
  edge_freq_dir <- Reduce("+", lapply(boot_adj_list_alpha, function(adj_matrix) {
    adj_matrix != 0 & t(adj_matrix) == 0
  })) / B_success
  dimnames(edge_freq_dir) <- dimnames(original_adj_alpha)
  
  
  edge_freq_skel <- Reduce("+", lapply(boot_adj_list_alpha, function(adj_matrix) {
    sk <- (adj_matrix + t(adj_matrix)) != 0
    diag(sk) <- FALSE
    sk
  })) / B_success
  dimnames(edge_freq_skel) <- dimnames(original_adj_alpha)
  
  
  hd_values <- sapply(boot_adj_list_alpha, function(adj_matrix) {
    skel_orig <- (original_adj_alpha + t(original_adj_alpha)) != 0
    skel_boot <- (adj_matrix + t(adj_matrix)) != 0
    diag(skel_orig) <- FALSE
    diag(skel_boot) <- FALSE
    sum(xor(skel_orig, skel_boot)) / 2
  })
  
  
  shd_values <- sapply(boot_adj_list_alpha, function(adj_matrix) {
    pcalg::shd(to_graph(adj_matrix), g_orig)
  })
  
  performance_metrics <- as.data.frame(t(sapply(boot_adj_list_alpha, function(adj_matrix) {
    skel_orig <- (original_adj_alpha + t(original_adj_alpha)) != 0
    skel_boot <- (adj_matrix + t(adj_matrix)) != 0
    diag(skel_orig) <- FALSE
    diag(skel_boot) <- FALSE
    
    TP <- sum( skel_orig &  skel_boot) / 2
    FP <- sum(!skel_orig &  skel_boot) / 2
    FN <- sum( skel_orig & !skel_boot) / 2
    TN <- p * (p - 1) / 2 - TP - FP - FN
    
    c(recall    = TP / (TP + FN),
      precision = TP / (TP + FP),
      fpr       = FP / (FP + TN))
  })))
  
  parent_stability <- sapply(boot_adj_list_alpha, function(adj_matrix) {
    out_idx <- which(rownames(adj_matrix) == "overweight_obesity")
    parents <- which(adj_matrix[out_idx, ] != 0 & adj_matrix[, out_idx] == 0)
    
    result <- rep(0, nrow(adj_matrix))
    result[parents] <- 1
    names(result) <- rownames(adj_matrix)
    result
  })
  parent_freq <- rowMeans(parent_stability)
  
  list(
    label          = label,
    B_success      = B_success,
    edge_freq_dir  = edge_freq_dir,
    edge_freq_skel = edge_freq_skel,
    hd_values      = hd_values,
    shd_values     = shd_values,
    performance    = performance_metrics,
    parent_freq    = parent_freq
  )
}