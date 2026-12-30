# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Imputation
#
#
# Input:   02_data2impute.rds
#          
# Output:  data/long_format, mice_rf
# ------------------------------------------------------------------------------
#Load input
data2impute<-readRDS(here("data", "data2impute.rds"))

init<- mice(data2impute, maxit = 0)


predictorMatrix <- init$predictorMatrix
predictorMatrix[, "II1ID"] <- 0  
predictorMatrix["II1ID", ] <- 0  
predictorMatrix[, "bmi_sds_Kromeyer"] <- 0  
predictorMatrix["bmi_sds_Kromeyer", ] <- 0  


method <- init$method
method[!names(method) %in% c("II1ID", "bmi_sds_Kromeyer")] <- "rf"  
method["II1ID"] <- ""  
method["bmi_sds_Kromeyer"] <- ""  

set.seed(2054)

mice_rf<- mice(
  data2impute,
  method = method,
  predictorMatrix= predictorMatrix,
  m = 10,          
  maxit = 10,     
  printFlag = FALSE
)

long_format <- complete(mice_rf, "long", include = TRUE)


long_format$overweight_obesity <- ifelse(long_format$bmi_sds_Kromeyer > 1.28, 1, 0)


long_format$overweight_obesity <- factor(long_format$overweight_obesity,
                                           levels = c(0, 1),
                                           labels = c("no", "yes"))


long_format <- long_format%>%
  mutate(II98DNH = II97NVpH - II98PH)

long_format <- long_format %>%
  filter(!is.na(bmi_sds_Kromeyer))


#save output
saveRDS(long_format, file = here::here("data", "long_format.rds"))
saveRDS(mice_rf, file = here::here("data", "mice_rf.rds"))
