rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")

library(readxl)
library(tidyverse)
library(imputeTS)
library(ggplot2)

df.raw <- read_excel("Data/Lao PDR Tests Cases 2016_2023 All HFs.xlsx", 
                     sheet = "Data", col_types = "text") %>%
  mutate(Year = substr(periodcode, 1, 4),
         Period = as.numeric(periodcode),
         Cases = as.numeric(`MAL T: Positive`),
         Tests = as.numeric(`MAL T: Cases tested`)) %>%
  dplyr::select(-orgunitlevel1, -orgunitlevel4, -`MAL T: Positive`, -`MAL T: Cases tested`,
                -periodid, -periodname, -periodcode, -perioddescription)
sapply(df.raw, function(var) mean(is.na(var)))

### Add in population data
df.pop <- read_excel("Data/240314.1 Consolidated LLIN Campaign Data 2014-2023.xlsx", 
                     sheet = "Consolidated VC Data", col_types = "text", skip = 1) %>%
  mutate(HFCA_OUID = `HFCA OUID`,
         Population = as.numeric(ifelse(Population=="NA", NA, Population))) %>%
  group_by(Year, HFCA_OUID, Strata, Population) %>%
  summarise(Population = unique(Population)) %>%
  filter(!is.na(Population), !is.na(HFCA_OUID))

df.strata <- df.pop %>%
  group_by(HFCA_OUID, Year) %>%
  summarise(Strata = unique(Strata))

# If the HF has reported only one population value, use that for all years
# If the HF has reported in both 2019 and 2022, linear interpolate the values
df.pop.imp <- df.pop %>%
  data.frame() %>%
  dplyr::select(-Strata) %>%
  complete(nesting(HFCA_OUID), Year = sort(unique(df.raw$Year))) %>%
  group_by(HFCA_OUID) %>%
  na_interpolation(option = "linear")
length(unique(df.pop$HFCA_OUID)) * length(unique(df.raw$Year))

df.merged <- df.raw %>%
  merge(df.pop.imp, by.x = c("organisationunitid", "Year"), by.y = c("HFCA_OUID", "Year"),
        all.x = TRUE) %>%
  merge(df.strata, by.x = c("organisationunitid", "Year"), by.y = c("HFCA_OUID", "Year"),
        all.x = TRUE)
sapply(df.merged, function(var) mean(is.na(var)))
length(unique(df.raw$organisationunitid)) # 1622
length(unique(df.raw$organisationunitid)) * length(unique(df.raw$Period)) # matches
saveRDS(df.merged, "Temp/df.merged.rds")

df.merged %>% group_by(organisationunitdescription) %>% summarise(pop_NA_pct = mean(is.na(Population)))
# df.merged %>% group_by(Year) %>% summarise(Strata = paste0(unique(Strata), collapse = ";"))

df.summ <- df.merged %>%
  filter(!is.na(Strata),
         Strata != "Not Stratified") %>%
  group_by(Strata, Period) %>%
  summarise(Cases = sum(Cases, na.rm = T),
            Tests = sum(Tests, na.rm = T),
            Population = sum(Population, na.rm = T)) %>%
  group_by(Strata) %>%
  arrange(Period) %>%
  mutate(time = 1:n(),
         "Health Ceters" = ifelse(Strata %in% c("Stratum 3", "Stratum 4"), "Targeted for mass distribution", "Non-targeted"))
    
n.period <- length(unique(df.summ$Period))
ggplot(df.summ, aes(time, Cases, col = Strata)) +
  annotate("rect", xmin=2.5, xmax=6.5, ymin=-Inf, ymax=Inf, alpha=0.3, fill="gray") +
  annotate("rect", xmin=38.5, xmax=42.5, ymin=-Inf, ymax=Inf, alpha=0.3, fill="gray") +
  geom_point(size = 1) +
  geom_line() +
  theme_bw() +
  xlab("") +
  scale_x_continuous(breaks = c(seq(1, n.period, by = 6), n.period),
                     labels = c("Jan 2019", "Jul 2019", "Jan 2020", "Jul 2020", "Jan 2021", "Jul 2021",
                                "Jan 2022", "Jul 2022", "Jan 2023", "Jul 2023", "Dec 2023"),
                     expand = c(0.01, 0.01))
ggsave("Figures/Inc.png", width = 12, height = 6)

ggplot(df.target, aes(time, log(Cases+1), col = `Health Ceters`)) +
  annotate("rect", xmin=2.5, xmax=6.5, ymin=-Inf, ymax=Inf, alpha=0.3, fill="gray") +
  annotate("rect", xmin=38.5, xmax=42.5, ymin=-Inf, ymax=Inf, alpha=0.3, fill="gray") +
  geom_point(size = 1) +
  geom_line() +
  theme_bw() +
  xlab("") +
  scale_x_continuous(breaks = c(seq(1, n.period, by = 6), n.period),
                     labels = c("Jan 2019", "Jul 2019", "Jan 2020", "Jul 2020", "Jan 2021", "Jul 2021",
                                "Jan 2022", "Jul 2022", "Jan 2023", "Jul 2023", "Dec 2023"),
                     expand = c(0.01, 0.01))
ggsave("Figures/Loginc.png", width = 12, height = 6)

