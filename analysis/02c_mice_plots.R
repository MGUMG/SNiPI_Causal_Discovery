# Project: PRiSMA SNiP-I — Perinatal Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Postimputation Diagnostics
#
#
# Input:   long.format_postMI
#          
# Output:  strip/trace plots
# ------------------------------------------------------------------------------


#load data
mice_rf<-readRDS(here("data", "mice_rf.rds"))


### Mice Plots

pdf(file = here::here("results", "postMI_diagnostics.pdf"))
print(plot(mice_rf))
print(mice::stripplot(mice_rf))
dev.off()
