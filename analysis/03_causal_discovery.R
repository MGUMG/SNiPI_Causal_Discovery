# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Define Tiers, Causal Discovery
#
#
# Input:   long_format.rds
#          
# Output:  data/causalgraph05_noctx.rds
#-------------------------------------------------------------------------------

#Load input
long_format <- readRDS(here("data", "long_format.rds"))


#Build Tiers
# tier 1 : Preconceptional Period
# tier 2 : Pregnancy Period
# tier 3 : Predelivery Period
# tier 4 : Delivery Room
# tier 5 : Postnatal Period
# tier 6 : Childhood/Adolescent

tiers <- c(
  6,  # overweight_obesity
  5,  # II203PS
  4,  #II98DNH 
  1,  #IV302WH 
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
  1, # II211MS
  2, # II68AM
  4, #I99BE
  2) #II81AK

long_format_sub <- subset(long_format,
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

mids_format <- as.mids(long_format_sub)
long_format2 <- complete(mids_format, action = "all")


long_format_sub <- long_format_sub[, !names(long_format_sub) %in% c(".id", ".imp")]



causalgraph05_noctx <- tpc(suffStat = long_format2, 
                       indepTest = mixMItest, 
                       alpha = 0.05,
                       labels = colnames(long_format_sub),
                       conservative = TRUE,
                       maj.rule = FALSE,
                       tiers = tiers)

causalgraph01_noctx <- tpc(suffStat = long_format2, 
                             indepTest = mixMItest, 
                             alpha = 0.01,
                             labels = colnames(long_format_sub),
                             conservative = TRUE,
                             maj.rule = FALSE,
                             tiers = tiers)



saveRDS(causalgraph05_noctx, file = here::here("data", "causalgraph05_noctx.rds"))
saveRDS(causalgraph01_noctx, file = here::here("data", "causalgraph01_noctx.rds"))


