# Project: PRiSMA SNiP-I Determinants of Childhood Obesity
# Author:  Maximilian Groffmann
# Date:    2026/08/20
#
# Purpose: Postimputation Diagnostics
#
#
# Input:   data2impute
#          
# Output:  table1
# ------------------------------------------------------------------------------

long_format<-readRDS(here("data", "long_format.rds"))

#table1

table1 <- long_format %>%
  filter(.imp == 0) %>% 
  select(
    overweight_obesity,
    II211MS, IV302WH, IV31RA, II6ALT, II240MB,
    II214GD, IV1VB, II90GS, II68AM, II81AK,
    II64PP, II220GT, II93GG, II250GWG,
    II98PH, II98DNH, II99BE, II100EV,
    II202NHB, II202NH, II203PS
  ) %>%
  tbl_summary(
    by = overweight_obesity,
    statistic = list(all_continuous()  ~ "{mean} ({sd})",
                     all_categorical() ~ "{n} ({p}%)"),
    label = list(
      II6ALT ~ "Maternal age (years), mean (SD)",
      II240MB ~ "Maternal BMI (kg/m²), mean (SD)",
      IV302WH  ~ "High maternal education - yes, n (%)",
      IV31RA ~ "History of Smoking - yes, n (%)",
      II250GWG ~ "Gestational weight gain (kg), mean (SD)",
      IV1VB ~ "Attended preparation course - yes, n (%)",
      II211MS ~ "Maternal hypothyroidism - yes, n (%)",
      II214GD ~ "Gestational diabetes - yes, n (%)",
      II68AM   ~ "Amniocentesis - yes, n (%)",
      II64PP~ "Suspect Macroscopic Placenta - yes, n (%)",
      II81AK   ~ "Non-singleton pregnancy - yes, n (%)",
      II90GS ~ "Sex (male) - yes, n (%)",
      II220GT ~ "Gestational age (days), mean (SD)",
      II93GG ~ "Birth weight (g), mean (SD)",
      II100EV  ~ "Advanced neonatal care -yes n (%)",
      II99BE ~ "Base excess (mmol/L), mean (SD)",
      II98DNH ~ "Delta pH (venous-arterial), mean (SD)",
      II202NH ~ "Neonatal hypoglycemia - yes, n (%)",
      II202NHB ~ "Neonatal hyperbilirubinemia - yes, n (%)",
      II203PS ~ "Normal neonatal ultrasound (Kidney/Brain - yes, n (%)"
    ),
    missing      = "always",
    missing_text = "Missing",
    missing_stat = "{N_miss} ({p_miss}%)"
  ) %>%
  add_overall(col_label = "**All**  \nN = {N}", last = FALSE) %>%
  modify_header(label = "**Baseline characteristic (Selection)**")


table_style <- function(x) {
  x %>%
    opt_table_font(font = "Times New Roman") %>%
    tab_options(
      table.font.size          = px(11),
      column_labels.font.size  = px(11),
      footnotes.font.size      = px(9),
      source_notes.font.size   = px(9),
      data_row.padding         = px(2),
      table.border.top.style   = "none",
      table.border.bottom.style = "none"
    )
}


#save table
table1 %>% as_gt() %>% gtsave(filename = "table1.rtf")

table1 %>% as_gt() %>% table_style() %>% gtsave(filename = "table1.rtf")
