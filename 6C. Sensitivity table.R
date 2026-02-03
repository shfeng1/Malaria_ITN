rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
est.start <- "202204"; est.end=add_month(est.start, 12); est.ref <- "2021Q4"
ctl.start <- "202104"; ctl.end=add_month(ctl.start, 12); ctl.ref <- "2020Q4"
Stratum <- "Stratum 4"; ctl.year <- "2021"
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)),
         Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, ifelse(Month %in% 4:6, 2, ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == Stratum)
##################################################################################################################
tbl.alpha <- boot_summarize(df.in, ctl.year, Stratum, main=FALSE, prop_eff_trt=0.3) %>%
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, prop_eff_trt=0.4)) %>%
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, prop_eff_trt=alpha)) %>% # reported result
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, prop_eff_trt=0.5)) %>%
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, prop_eff_trt=0.6)) %>%
  mutate(var="Proportion of effective treatment", 
         Quarter=factor(Quarter, levels=c("2022Q2", "2022Q3", "2022Q4", "\\textbf{Total}")),
         value=ifelse(prop_eff_trt==0.468, "0.468 (main analysis)", prop_eff_trt)) %>%
  reshape2::dcast(var + value ~ Quarter, value.var="lambda_CI")

tbl.rho <- boot_summarize(df.in, ctl.year, Stratum, main=FALSE, reporting=0.5) %>%
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, reporting=0.7)) %>%
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, reporting=rho)) %>% # reported result
  rbind(boot_summarize(df.in, ctl.year, Stratum, main=FALSE, reporting=1)) %>%
  mutate(var="Reporting rate", 
         Quarter=factor(Quarter, levels=c("2022Q2", "2022Q3", "2022Q4", "\\textbf{Total}")),
         value=ifelse(reporting==rho, "0.87 (main analysis)", reporting)) %>%
  reshape2::dcast(var + value ~ Quarter, value.var="lambda_CI")

kbl(rbind(tbl.alpha, tbl.rho), format = "latex", booktabs = TRUE, escape = FALSE, align = c("l", "l", rep("c", 4)),
    col.names = c("Parameter", "Value", names(tbl.alpha)[3:6]), 
    caption = "Sensitivity analysis results from varying input parameters") %>%
  kable_styling(latex_options = c("hold_position", "scale_down")) %>%
  row_spec(0, bold = TRUE) %>%
  column_spec(1, width = "9em") %>%
  column_spec(2, width = "10em") %>%
  column_spec(3:5, width = "8em") %>%
  column_spec(6, width = "10em") %>%
  collapse_rows(columns = 1, valign = "middle")

