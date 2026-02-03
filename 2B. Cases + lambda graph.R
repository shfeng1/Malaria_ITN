rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
##################################################################################################################
df.plot <- readRDS("Temp/df.out.rds") %>% 
  filter(Period >= "201907", Period <= "202212") %>%
  # mutate(target = ifelse(Strata2022 %in% c("Stratum 3", "Stratum 4"), "Targeted", "Non-targeted")) %>%
  group_by(Strata2022, Period) %>%
  summarise(Cases = sum(Cases),
            lambda = mean(lambda)) %>%
  group_by(Strata2022) %>% arrange(Period) %>%
  mutate(time = 1:n(),
         strata.lab = ifelse(Strata2022 %in% c("Stratum 3", "Stratum 4"), paste0(Strata2022, " (targeted)"),
                             paste0(Strata2022, " (non-targeted)")))
##################################################################################################################
ggplot(df.plot) +
  annotate("rect", xmin=30.8, xmax=34.2, ymin=-Inf, ymax=Inf, alpha=0.2, fill="olivedrab") +
  geom_point(aes(time, Cases, color = strata.lab)) +
  geom_line(aes(time, Cases, color = strata.lab)) +
  theme_bw() + labs(color="", linetype="", x="", y="") +
  scale_y_continuous(limits = c(0, 600), breaks = seq(0, 600, 200)) +
  scale_x_continuous(breaks = x.breaks, labels = x.labs, expand = c(0.03, 0.03)) +
  scale_color_manual(values=c(pal_npg("nrc")(10)[c(6, 9, 1)], "black")) +
  my.theme
ggsave("Figures/Incidence.png", width = 18, height = 10)
##################################################################################################################
ggplot(df.plot %>% filter(Strata2022 %in% c("Stratum 3", "Stratum 4"))) +
  annotate("rect", xmin=30.8, xmax=34.2, ymin=-Inf, ymax=Inf, alpha=0.2, fill="olivedrab") +
  geom_point(aes(time, lambda, color = strata.lab)) +
  geom_line(aes(time, lambda, color = strata.lab)) +
  theme_bw() + labs(color="", linetype="", x="", y="") +
  scale_y_continuous(limits = c(0.01326, 0.01334), breaks = seq(0.01326, 0.01334, 0.00002)) +
  scale_x_continuous(breaks = x.breaks, labels = x.labs, expand = c(0.03, 0.03)) +
  scale_color_manual(values=c(pal_npg("nrc")(10)[1], "black")) +
  my.theme
ggsave("Figures/Calibrated lambda.png", width = 18, height = 10)
##################################################################################################################
df.annual <- readRDS("Temp/df.out.rds") %>% 
  filter(Period >= "201907", Period <= "202212") %>%
  group_by(Strata2022) %>%
  summarise(Cases = sum(Cases) / 42 * 12,
            Population = sum(Population) / 42) %>%
  mutate(h = Cases / Population * 1000)
