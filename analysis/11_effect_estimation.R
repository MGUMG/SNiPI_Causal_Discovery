# Project: PRiSMA SNiP-I  Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: effect estimation
#
#
# Input:   data/long_format
#          
# Output:  results/table_AME
# ------------------------------------------------------------------------------


#load data
long_format <-readRDS(here("data", "long_format.rds"))
causalgraph05_noctx <-readRDS(here("data", "causalgraph05_noctx.rds"))

original_adj_05_noctx <- as(causalgraph05_noctx, "amat")


#test for O sets
x1 <- 4   # IV302WH
x2 <- 10  # IV1VB
x3 <- 17  # II240MB
y  <- 1   #overweight_obesity

original_adj_05_noct_max<-pcalg::addBgKnowledge(original_adj_05_noctx, verbose = FALSE, checkInput = FALSE)


pcalg::optAdjSet(original_adj_05_noct_max, x1, y)##II240MB #II6ALT
pcalg::optAdjSet(original_adj_05_noct_max, x2, y)#IV302WH  #II240MB
pcalg::optAdjSet(original_adj_05_noct_max, x3, y)#II6ALT

gac(original_adj_05_noct_max, x1, y, c(15,17), type = "cpdag")
gac(original_adj_05_noct_max, x2, y, c(4,17), type = "cpdag")
gac(original_adj_05_noct_max, x3, y, 15, type = "cpdag")


#check positivity assumption 

data_bal.tab <-  filter(long_format, .imp != 0)


data_bal.tab$Propensity_Score <- fitted(glm(IV1VB ~ II240MB + IV302WH, family = binomial, data = data_bal.tab))


bal.plot(IV1VB ~ Propensity_Score, data = data_bal.tab, var.name = "Propensity_Score",
         which = "unadjusted", type = "histogram", mirror = TRUE, bins = 20)


data_bal.tab$Propensity_Score <- fitted(glm(IV302WH ~ II240MB + II6ALT, family = binomial, data = data_bal.tab))

bal.plot(IV302WH ~ Propensity_Score, data = data_bal.tab, var.name = "Propensity_Score",
         which = "unadjusted", type = c("histogram"), mirror = TRUE, bins = 20)


mids_format <- as.mids(long_format)

#models

#IV302WH
mod_IV302WH <- with(data = mids_format,
                     expr = glm(overweight_obesity ~ IV302WH + II240MB + II6ALT,
                                family = binomial(link = "logit")))

#IV1B
mod_IV1VB <- with(data = mids_format,
                 expr = glm(overweight_obesity ~ IV1VB + IV302WH + II240MB,
                            family = binomial(link = "logit")))


#II240MB
mod_II240MB<- with(data = mids_format,
                    expr = glm(overweight_obesity ~ II240MB + II6ALT,
                               family = binomial(link = "logit")))




#Conterfactual Comparisons

#IVIB
#single effects

avg_single_II240MB <- avg_comparisons(mod_II240MB,
                                      variables = list(II240MB = c(20, 27),
                                                       II6ALT = "iqr"))

avg_single_IV1VB <- avg_comparisons(mod_IV1VB,
                              variables = list(IV1VB = "revreference",
                                               II240MB = c(20, 27),
                                               IV302WH = "revreference"))

avg_single_IV302WH <- avg_comparisons(mod_IV302WH,
                                      variables = list(IV302WH = "revreference",
                                                       II6ALT = "iqr",
                                                       II240MB = c(20, 27)))


#table
data_AME <- data.frame(
  Variable = c("Maternal BMI (II240MB)",
               "Birth preparation class (IV1VB)",
               "Maternal education (IV302WH)"),
  Comparison = c("Overweight vs Normalweight",
                 "No vs yes",
                 "Low vs high"),
  Estimate = c(avg_single_II240MB$estimate[1], avg_single_IV1VB$estimate[2], avg_single_IV302WH$estimate[3]))


table_AME <- flextable(data_AME) %>%
  colformat_double(j = "Estimate", digits = 3) %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 12, part = "all") %>%
  autofit() 

save_as_docx(table_AME, path = here::here("results", "AME_maternal_risk_burden.docx"))
