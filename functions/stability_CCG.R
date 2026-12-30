run_one_bootstrap <- function(b) {
  
  set.seed(2054 + b)
  
  
  boot_idx_outcome <- sample(nrow(outcome_cohort),
                             size = nrow(outcome_cohort),
                             replace = TRUE)
  boot_outcome <- outcome_cohort[boot_idx_outcome, ]
  
  boot_idx_rest <- sample(nrow(rest_cohort),
                          size = nrow(rest_cohort),
                          replace = TRUE)
  boot_rest <- rest_cohort[boot_idx_rest, ]
  
  boot_data <- rbind(boot_outcome, boot_rest)
  
  
  init_b <- mice(boot_data, maxit = 0)
  
  predictorMatrix_b <- init_b$predictorMatrix
  predictorMatrix_b[, "II1ID"] <- 0
  predictorMatrix_b["II1ID", ] <- 0
  predictorMatrix_b[, "bmi_sds_Kromeyer"] <- 0
  predictorMatrix_b["bmi_sds_Kromeyer", ] <- 0
  
  method_b <- init_b$method
  method_b[!names(method_b) %in% c("II1ID", "bmi_sds_Kromeyer")] <- "rf"
  method_b["II1ID"] <- ""
  method_b["bmi_sds_Kromeyer"] <- ""
  
  
  mice_rf_b <- mice(
    boot_data,
    method = method_b,
    predictorMatrix = predictorMatrix_b,
    m = 10,
    maxit = 10,
    printFlag = FALSE
  )
  
  long_b <- complete(mice_rf_b, "long", include = TRUE)
  
  long_b$overweight_obesity <- ifelse(long_b$bmi_sds_Kromeyer > 1.28, 1, 0)
  
  long_b$overweight_obesity <- factor(long_b$overweight_obesity,
                                           levels = c(0, 1),
                                           labels = c("no", "yes"))
  
  long_b <- long_b %>%
    mutate(II98DNH = II97NVpH - II98PH)
  
  long_b <- long_b %>% filter(!is.na(bmi_sds_Kromeyer))
  
  long_b_sub <- subset(long_b,
                       select = c("overweight_obesity",
                                  ".id",
                                  ".imp",
                                  "II203PS",
                                  "II98DNH",
                                  "IV302WH",
                                  "II202NH",
                                  "II214GD",
                                  "II100EV",
                                  "II64PP",
                                  "II90GS",
                                  "IV1VB",
                                  "IV31RA",
                                  "II202NHB",
                                  "II220GT",
                                  "II93GG",
                                  "II6ALT",
                                  "II250GWG",
                                  "II240MB",
                                  "II211MS",
                                  "II68AM",
                                  "II99BE",
                                  "II81AK"))
  
  mids_b   <- as.mids(long_b_sub)
  mi_dat_b <- complete(mids_b, action = "all")
  
  tiers_b <- c(
    6,  # overweight_obesity
    5,  # II203PS
    4,  # II98DNH
    1,  # IV302WH
    5,  # II202NH
    2,  # II214GD
    4,  # II100EV
    3,  # II64PP
    2,  # II90GS
    2,  # IV1VB
    1,  # IV31RA
    5,  # II202NHB
    3,  # II220GT
    3,  # II93GG
    1,  # II6ALT
    2,  # II250GWG
    1,  # II240MB
    1,  # II211MS
    2,  # II68AM
    4,  # II99BE
    2)  # II81AK
  
  labels_b <- setdiff(colnames(long_b_sub), c(".id", ".imp"))
  
  
  pc_boot_05_noctx <- tpc(
    suffStat     = mi_dat_b,
    indepTest    = mixMItest,
    alpha        = 0.05,
    labels       = labels_b,
    conservative = TRUE,
    maj.rule     = FALSE,
    tiers        = tiers_b
  )
  
  pc_boot_01_noctx <- tpc(
    suffStat     = mi_dat_b,
    indepTest    = mixMItest,
    alpha        = 0.01,
    labels       = labels_b,
    conservative = TRUE,
    maj.rule     = FALSE,
    tiers        = tiers_b
  )
  
  list(
    alpha_05_noctx = as(pc_boot_05_noctx, "amat"),
    alpha_01_noctx = as(pc_boot_01_noctx, "amat"),
    mids_b         = mids_b
  )
}
