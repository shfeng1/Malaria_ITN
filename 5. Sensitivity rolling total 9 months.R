rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
Stratum <- "Stratum 4"
rolling <- 9 # either 3 or 9 months
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)), Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, ifelse(Month %in% 4:6, 2, ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == Stratum)
##################################################################################################################
df.pre.inc1 <- RMSE_summarize(df.in, years_ago=1) %>% 
  mutate(ctl.year=2021, mod.lab = "(2) Alternative model: case model", 
         est_Cases=inc_Cases, diff=est_Cases-Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_Cases, diff, mod.lab) %>%
  arrange(Period) %>% 
  mutate(diff_total = abs(rollsum(diff, rolling, align = "left", fill = NA)),
         trt.eff = 1489)
df.pre.inc2 <- RMSE_summarize(df.in, years_ago=2) %>% 
  mutate(ctl.year=2020, mod.lab = "(2) Alternative model: case model", 
         est_Cases=inc_Cases, diff=est_Cases-Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_Cases, diff, mod.lab) %>% arrange(Period) %>% 
  mutate(diff_total = abs(rollsum(diff, rolling, align = "left", fill = NA)),
         trt.eff = 666)

df.pre.loginc1 <- RMSE_summarize(df.in, years_ago=1) %>% 
  mutate(ctl.year=2021, mod.lab = "(3) Alternative model: log case model", 
         est_Cases=loginc_Cases, diff=est_Cases-Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_Cases, diff, mod.lab) %>% arrange(Period) %>% 
  mutate(diff_total = abs(rollsum(diff, rolling, align = "left", fill = NA)),
         trt.eff = 1476)
df.pre.loginc2 <- RMSE_summarize(df.in, years_ago=2) %>% 
  mutate(ctl.year=2020, mod.lab = "(3) Alternative model: log case model", 
         est_Cases=loginc_Cases, diff=est_Cases-Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_Cases, diff, mod.lab) %>% arrange(Period) %>% 
  mutate(diff_total = abs(rollsum(diff, rolling, align = "left", fill = NA)),
         trt.eff = 650)

df.pre.lambda1 <- pred_forward(df.in, "201901", "201912", "2018Q4", "201801", "201812", "2017Q4", maxtime = 270) %>%
  rbind(pred_forward(df.in, "202001", "202012", "2019Q4", "201901", "201912", "2018Q4", maxtime = 270)) %>%
  rbind(pred_forward(df.in, "202101", "202112", "2020Q4", "202001", "202012", "2019Q4", maxtime = 270)) %>% group_by(Period) %>%
  summarise(lambda_Cases = mean(lambda_Cases)) %>%
  filter(Period >= "201907", Period <= "202112") %>%
  mutate(time=1:n(), ctl.year=2021, trt.eff = 844)

df.pre.lambda2 <- pred_forward(df.in, "201901", "201912", "2018Q4", "201701", "201712", "2016Q4", maxtime = 270) %>%
  rbind(pred_forward(df.in, "202001", "202012", "2019Q4", "201801", "201812", "2017Q4", maxtime = 270)) %>%
  rbind(pred_forward(df.in, "202101", "202112", "2020Q4", "201901", "201912", "2018Q4", maxtime = 270)) %>% group_by(Period) %>%
  summarise(lambda_Cases = mean(lambda_Cases)) %>%
  filter(Period >= "201907", Period <= "202112") %>%
  mutate(time=1:n(), ctl.year=2020, trt.eff = 427)

df.pre.lambda <- rbind(df.pre.lambda1, df.pre.lambda2) %>%
  mutate(mod.lab="(1) Main result: log lambda model", est_Cases=lambda_Cases) %>%
  merge(df.pre.inc1 %>% dplyr::select(Period, Cases)) %>%
  arrange(Period) %>% group_by(ctl.year) %>%
  mutate(Period = as.numeric(Period),
         diff = est_Cases-Cases,
         diff_total = abs(rollsum(diff, rolling, align = "left", fill = NA)))

df.plot <- rbind(df.pre.lambda, df.pre.inc1, df.pre.inc2, df.pre.loginc1, df.pre.loginc2) %>%
  filter(!is.na(diff_total)) %>%
  group_by(ctl.year, mod.lab) %>% arrange(Period) %>% 
  mutate(time = 1:n(),
         year.lab = ifelse(ctl.year==2021, "(a) Main result:\nprior year as control", 
                           "(b) Alternative control:\ntwo years ago"))

bg <- expand.grid(year.lab = unique(df.plot$year.lab), mod.lab = unique(df.plot$mod.lab))
bg$gray <- !(bg$year.lab == sort(unique(df.plot$year.lab))[1] & bg$mod.lab == sort(unique(df.plot$mod.lab))[1])

ggplot(df.plot, aes(time, diff_total)) +
  geom_rect(data = subset(bg, gray), aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
    fill = "lightgray", alpha = 0.4, inherit.aes = FALSE) +
  geom_point() +
  geom_line() +
  # rolling 3-month Q4 - statistical significant
  geom_hline(aes(yintercept=trt.eff), linetype = "dashed", color = "steelblue4", linewidth = 1) +
  theme_bw() + xlab("") + ylab("") +
  # scale_y_continuous(limits = c(0, 1800), breaks = seq(0, 1800, 600)) +
  scale_x_continuous(breaks = x.breaks, labels = x.labs, expand = c(0.04, 0.01)) +
  facet_grid(year.lab ~ mod.lab) + my.theme +
  theme(axis.text = element_text(size = 30), strip.text = element_text(size = 34, face = "bold"),
        legend.text = element_text(size = 34), legend.key.size = unit(4, "cm"))
ggsave("Figures/Rolling total 9 months.png", width = 32, height = 13)
