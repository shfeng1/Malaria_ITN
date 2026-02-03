rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")

df.merged <- readRDS("Temp/df.merged.rds")
stra1.list <- with(df.merged, unique(organisationunitid[!is.na(Strata) & Strata=="Malaria free" & Year==2022]))
stra2.list <- with(df.merged, unique(organisationunitid[!is.na(Strata) & Strata=="Stratum 2" & Year==2022]))
stra3.list <- with(df.merged, unique(organisationunitid[!is.na(Strata) & Strata=="Stratum 3" & Year==2022]))
stra4.list <- with(df.merged, unique(organisationunitid[!is.na(Strata) & Strata=="Stratum 4" & Year==2022]))
stra.other <- unique(df.merged$organisationunitid[!df.merged$organisationunitid %in% c(stra1.list, stra2.list, stra3.list, stra4.list)])

df.model <- df.merged %>%
  mutate(id = organisationunitid,
         Cases = ifelse(is.na(Cases), 0, Cases), # Replace NA cases with 0
         h = Cases / Population / 30, # Calculate incidence. Convert to a daily scale
         h = ifelse((h==0)|(is.na(h)), 5e-8, h), # Force a safety floor in the incidence so it is never 0. Observed minimum h is 5e-07
         # see if it is sensitive to the choice of floor
         Strata2022 = ifelse(id %in% stra1.list, "Malaria free",
                             ifelse(id %in% stra2.list, "Stratum 2",
                                    ifelse(id %in% stra3.list, "Stratum 3",
                                           ifelse(id %in% stra4.list, "Stratum 4", "Unknown"))))) %>%
  filter(Strata2022 != "Unknown")
length(unique(df.model$id)) * length(unique(df.model$Period))
min(df.model$Cases[df.model$Cases>0] / df.model$Population[df.model$Cases>0] / 30, na.rm = T) # 5e-07
min(df.model$Cases[df.model$Cases>0] / df.model$Population[df.model$Cases>0] * 12 * 1000, na.rm = T) # 0.18 annually per 1000 population
##################################################################################################################
df.count <- df.model %>% filter(Period >= "201907", Period <= "202112")
with(df.count %>% filter(Strata2022 %in% c("Malaria free", "Stratum 2")), sum(Cases) / sum(Population) * 1000 * 12)
with(df.count %>% filter(Strata2022 == "Malaria free"), sum(Cases) / sum(Population) * 1000 * 12)
with(df.count %>% filter(Strata2022 == "Stratum 2"), sum(Cases) / sum(Population) * 1000 * 12)
with(df.count %>% filter(Strata2022 == "Stratum 3"), sum(Cases) / sum(Population) * 1000 * 12)
with(df.count %>% filter(Strata2022 == "Stratum 4"), sum(Cases) / sum(Population) * 1000 * 12)
##################################################################################################################
df.pop <- df.model %>% filter(Period >= "202001", Period <= "202112") %>%
  group_by(Strata2022, organisationunitid) %>%
  summarise(Population = mean(Population),
            API = sum(Cases) / 2 / Population * 1000) %>%
  mutate(elimination = (API < 1)) %>%
  group_by(elimination) %>%
  summarise(Population = sum(Population))
##################################################################################################################
##### 1. TABLE OF NEED TO GET THE PARAMETERS FROM LOCAL TEAM
##### 2. MISSING VALUES
df.model$prop_import <- 26/297 # proportion of imported cases
df.model$alpha <- 0.468 # proportion of effective treated cases, 0 if no control
df.model$beta <- 0.513 # proportion of radical cure, 0 if no control
df.model$rho <- 0.87 # reporting rate, usually greater than alpha i.e., all treated cases are reported
df.model$omega <- 1 # vector control, 1 if no control
# df.model$sigma=c(1/15,1/15)  # treatment delays last on average 15 days, required only for model with delayed access to treatment
saveRDS(df.model, "Temp/df.model.rds")
##################################################################################################################
df.out <- calibrate_vivax_equilibrium(df = df.model, return.all = TRUE)
summary(df.out$h)
summary(df.out$lambda)
saveRDS(df.out, "Temp/df.out.rds")
df.out <- readRDS("Temp/df.out.rds")
