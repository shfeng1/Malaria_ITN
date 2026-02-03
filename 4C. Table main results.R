rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
##################################################################################################################
tbl.quar <- rbind(table_summarize("Stratum 4"), table_summarize("Stratum 3"))
kbl(tbl.quar, format = "latex", booktabs = TRUE, escape = FALSE, align = rep("c", 6),
    col.names = c("Stratum (population)", "Estimating quarter", "Reported cases", "Estimated cases averted",
                  "Estimated cases averted per 1000", "Relative Rates"), 
    caption = "Summary of monthly reported incidence and estimated treatment effect") %>%
  kable_styling(latex_options = c("hold_position", "scale_down")) %>%
  row_spec(0, bold = TRUE) %>%
  column_spec(1, width = "7em") %>%
  column_spec(2:3, width = "6em") %>%
  column_spec(4:5, width = "9em") %>%
  column_spec(6, width = "5em") %>%
  collapse_rows(columns = 1, valign = "middle")
