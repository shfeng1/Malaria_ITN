rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
est.start <- "202204"; est.end=add_month(est.start, 12); est.ref <- "2021Q4"
ctl.start <- "202104"; ctl.end=add_month(ctl.start, 12); ctl.ref <- "2020Q4"
Stratum <- "Stratum 3" # need to run it for both Stratum 4 and 3
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)),
         Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, 
                          ifelse(Month %in% 4:6, 2,
                                 ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == Stratum)
N <- length(unique(df.in$id))
##################################################################################################################
doMC::registerDoMC(cores = parallel::detectCores())
boot.out <- foreach(b = 1:1000,
                    .combine = "rbind",
                    .errorhandling = "remove") %dopar%
  {
    set.seed(b)
    boot.ind <- sample(sort(unique(df.in$id)), N, replace = T)
    df.boot <- rbindlist(lapply(1:N, function(i) df.in %>% filter(id==boot.ind[i]) %>% mutate(id=i) ))
    back_propagate(df.boot, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, boot=b) %>% mutate(sim = b)
  }
saveRDS(boot.out, paste0("Temp/", Stratum, "/boot.out2021.rds"))