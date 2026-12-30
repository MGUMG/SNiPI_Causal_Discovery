# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Stability Analysis Causal Discovery
#
#
# Input:   data/data2impute,causalgraph05_noctx, causalgraph01_noctx
#          
# Output:  data/boot_adj_05/01_noctx, original_adj_05/01_noctx, eval_05/01_noctx
#-------------------------------------------------------------------------------


#load data
data2impute<-readRDS(here("data", "data2impute.rds"))
causalgraph05_noctx <-readRDS(here("data", "causalgraph05_noctx.rds"))
causalgraph01_noctx <-readRDS(here("data", "causalgraph01_noctx.rds"))



outcome_cohort <- data2impute %>% filter(!is.na(bmi_sds_Kromeyer))
rest_cohort    <- data2impute %>% filter(is.na(bmi_sds_Kromeyer))


source(here::here("functions", "stability_CCG.R"))


B <- 100

n_workers <- max(1, parallel::detectCores() - 1)
plan(multisession, workers = n_workers)

boot_adj_list <- future_lapply(
  1:B,
  function(b) tryCatch(run_one_bootstrap(b), error = function(e) NULL),
  future.seed = TRUE
)

plan(sequential)


n_failed   <- sum(sapply(boot_adj_list, is.null))
idx_failed <- which(sapply(boot_adj_list, is.null))

boot_adj_list <- Filter(Negate(is.null), boot_adj_list)
B_success     <- length(boot_adj_list)


boot_adj_05_noctx <- lapply(boot_adj_list, `[[`, "alpha_05_noctx")
boot_adj_01_noctx <- lapply(boot_adj_list, `[[`, "alpha_01_noctx")
boot_mids_list    <- lapply(boot_adj_list, `[[`, "mids_b")


source(here::here("functions", "evaluate_CCG.R"))



original_adj_05_noctx <- as(causalgraph05_noctx, "amat")
original_adj_01_noctx <- as(causalgraph01_noctx, "amat")


eval_05_noctx <- evaluate_bootstrap(boot_adj_05_noctx,
                                    original_adj_05_noctx,
                                    "alpha = 0.05, ohne context")

eval_01_noctx <- evaluate_bootstrap(boot_adj_01_noctx,
                                    original_adj_01_noctx,
                                    "alpha = 0.01, ohne context")


saveRDS(boot_adj_05_noctx, file = here::here("data", "boot_adj_05_noctx.rds"))
saveRDS(boot_adj_01_noctx, file = here::here("data", "boot_adj_01_noctx.rds"))
saveRDS(original_adj_05_noctx , file = here::here("data", "original_adj_05_noctx.rds"))
saveRDS(original_adj_01_noctx, file = here::here("data", "original_adj_01_noctx.rds"))
saveRDS(eval_05_noctx, file = here::here("data", "eval_05_noctx.rds"))
saveRDS(eval_01_noctx, file = here::here("data", "eval_01_noctx.rds"))