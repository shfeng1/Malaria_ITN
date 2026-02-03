rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
est.start <- "202204"; est.end=add_month(est.start, 12); est.ref <- "2021Q4"
ctl.start <- "202104"; ctl.end=add_month(ctl.start, 12); ctl.ref <- "2020Q4"
Stratum <- "Stratum 4"
rho.sense <- 1 # Change rho for sensitivity: 0.5, 0.7, 1
##################################################################################################################
# # re-fit calibration
# df.model <- readRDS("Temp/df.model.rds")
# df.model$rho <- rho.sense
# df.out <- calibrate_vivax_equilibrium(df = df.model, return.all = TRUE)
# saveRDS(df.out, paste0("Temp/df.out.rho=", rho.sense, ".rds"))
##################################################################################################################
df.in <- readRDS(paste0("Temp/df.out.rho=", rho.sense, ".rds")) %>%
  mutate(Year = as.numeric(substr(Period, 1, 4)), Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, ifelse(Month %in% 4:6, 2, ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter), lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == Stratum)
N <- length(unique(df.in$id))
##################################################################################################################
# also pull up the number of true underlying infections at different reporting rates, and see if they make sense
# df.sens <- back_propagate(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, reporting=rho.sense)
# (562-844)/844
# (942-844)/844
##################################################################################################################
nCore <- parallel::detectCores()
doMC::registerDoMC(cores = parallel::detectCores())
boot.out <- foreach(b = 1:1000,
                    .combine = "rbind",
                    .errorhandling = "remove") %dopar%
  {
    set.seed(b)
    boot.ind <- sample(sort(unique(df.in$id)), N, replace = T)
    df.boot <- rbindlist(lapply(1:N, function(i) df.in %>% filter(id==boot.ind[i]) %>% mutate(id=i) ))
    back_propagate(df.boot, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, boot=b, reporting=rho.sense) %>% mutate(sim = b)
  }
saveRDS(boot.out, paste0("Temp/", Stratum, "/Sensitivity rho=", rho.sense, "/boot.out2021.rds"))
