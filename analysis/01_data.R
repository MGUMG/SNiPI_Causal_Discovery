
# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Prepare Data,
#          missingness and preimputation diagnostics
#
# Input:   SNiPI_dataset_raw
#          
# Output:  data/data2impute.rds.
# ------------------------------------------------------------------------------

#check source
here::here() 
#load packages
source(here::here("analysis", "00_packages.R"))

#Load input
dbname <- "G:/....accdb"
con <- RODBC::odbcConnectAccess2007(dbname)

SNiPI_dataset_raw <- RODBC::sqlFetch(con, "SNiPI_dataset_raw")

#check data
glimpse(SNiPI_dataset_raw)
sapply(SNiPI_dataset_raw, class)
sapply(Filter(is.factor, SNiPI_dataset_raw), nlevels)
lapply(Filter(is.factor, SNiPI_dataset_raw),unique)
lapply(Filter(is.factor, SNiPI_dataset_raw), table, useNA = "always")
naniar::miss_var_summary(SNiPI_dataset_raw) %>% print (n =Inf)


keep_vars <- naniar::miss_var_summary(SNiPI_dataset_raw) %>%
  dplyr::filter(pct_miss <= 30) %>%
  dplyr::pull(variable)
keep_vars <- unique(c("II1ID", "bmi_sds_Kromeyer", keep_vars))

SNiPI_dataset <- subset(SNiPI_dataset_raw, select = keep_vars)

psych::describe(SNiPI_dataset)
                        
# Extract "core variables" from literature, see Table 1 and S2

core_var <- c("II1ID",
          "bmi_sds_Kromeyer",
          "II203PS",
          "II98PH",
          "II97NVpH",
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
          "II81AK")

SNiPI_dataset_core <- subset(SNiPI_dataset, select = core_var)


flux <- mice::flux(SNiPI_dataset_core)

outlist <- row.names(flux)[flux$outflux > 0.5]

keep_vars <- unique(c("II1ID", "bmi_sds_Kromeyer", outlist))

SNiPI_dataset_core <- subset(SNiPI_dataset_core, select = keep_vars)
                             
#save output
saveRDS(SNiPI_dataset_core, file = here::here("data", "data2impute.rds"))