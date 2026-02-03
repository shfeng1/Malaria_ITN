rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
Stratum <- "Stratum 4"
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)), Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, ifelse(Month %in% 4:6, 2, ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == Stratum)
##################################################################################################################
df.post.lambda <- boot_summarize(df.in, "2021", Stratum) %>% rbind(boot_summarize(df.in, "2020", Stratum)) %>%
  mutate(mod.lab="(1) Main result: log lambda model", est_Cases=lambda_Cases, est_lo=lambda_lo, est_hi=lambda_hi) %>%
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)

df.post.inc <- boot_summarize(df.in, "2021", Stratum) %>% rbind(boot_summarize(df.in, "2020", Stratum))  %>%
  mutate(mod.lab="(2) Alternative model: case model", est_Cases=inc_Cases, est_lo=inc_lo, est_hi=inc_hi) %>%
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)

df.post.loginc <- boot_summarize(df.in, "2021", Stratum) %>% rbind(boot_summarize(df.in, "2020", Stratum))  %>%
  mutate(mod.lab="(3) Alternative model: log case model", est_Cases=loginc_Cases, est_lo=inc_lo, est_hi=inc_hi) %>%
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)
  
df.post <- rbind(df.post.inc, df.post.loginc, df.post.lambda) %>% filter(Period >= "202201")

df.pre.lambda1 <- RMSE_summarize(df.in, years_ago=1) %>% 
  mutate(ctl.year=2021, mod.lab="(1) Main result: log lambda model", est_lo=NA, est_hi=NA, est_Cases=lambda_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)
df.pre.lambda2 <- RMSE_summarize(df.in, years_ago=2) %>% 
  mutate(ctl.year=2020, mod.lab="(1) Main result: log lambda model", est_lo=NA, est_hi=NA, est_Cases=lambda_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)

df.pre.inc1 <- RMSE_summarize(df.in, years_ago=1) %>% 
  mutate(ctl.year=2021, mod.lab="(2) Alternative model: case model", est_lo=NA, est_hi=NA, est_Cases=inc_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)
df.pre.inc2 <- RMSE_summarize(df.in, years_ago=2) %>% 
  mutate(ctl.year=2020, mod.lab="(2) Alternative model: case model", est_lo=NA, est_hi=NA, est_Cases=inc_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)

df.pre.loginc1 <- RMSE_summarize(df.in, years_ago=1) %>% 
  mutate(ctl.year=2021, mod.lab="(3) Alternative model: log case model", est_lo=NA, est_hi=NA, est_Cases=loginc_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)
df.pre.loginc2 <- RMSE_summarize(df.in, years_ago=2) %>% 
  mutate(ctl.year=2020, mod.lab="(3) Alternative model: log case model", est_lo=NA, est_hi=NA, est_Cases=loginc_Cases) %>% 
  dplyr::select(ctl.year, Period, Cases, est_lo, est_hi, est_Cases, mod.lab)
##################################################################################################################
# summarize treatment effects
df.post %>% filter(Period >= 202204) %>% group_by(mod.lab, ctl.year) %>% summarise(trt.eff = sum(est_Cases - Cases))
##################################################################################################################
# average pre-intervention errors
mean(abs(df.pre.lambda1$est_Cases - df.pre.lambda1$Cases))
mean(abs(df.pre.inc1$est_Cases - df.pre.inc1$Cases))
mean(abs(df.pre.loginc1$est_Cases - df.pre.loginc1$Cases))

median(abs(df.pre.lambda1$est_Cases - df.pre.lambda1$Cases))
median(abs(df.pre.inc1$est_Cases - df.pre.inc1$Cases))
median(abs(df.pre.loginc1$est_Cases - df.pre.loginc1$Cases))
##################################################################################################################
# graph all results
df.plot <- rbind(df.pre.inc1, df.pre.inc2, df.pre.loginc1, df.pre.loginc2, df.pre.lambda1, df.pre.lambda2, df.post) %>%
  group_by(ctl.year, mod.lab) %>% arrange(Period) %>% 
  mutate(time = 1:n(), est_Cases = ifelse(ctl.year==2020 & Period<=201812, NA, est_Cases),
         year.lab = ifelse(ctl.year==2021, "(a) Main result:\nprior year as control", 
                           "(b) Alternative control:\ntwo years ago"))

bg <- expand.grid(year.lab = unique(df.plot$year.lab), mod.lab = unique(df.plot$mod.lab))
bg$gray <- !(bg$year.lab == sort(unique(df.plot$year.lab))[1] & bg$mod.lab == sort(unique(df.plot$mod.lab))[1])

ggplot(df.plot) +
  geom_rect(data = subset(bg, gray), aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = "lightgray", alpha = 0.4, inherit.aes = FALSE) +
  annotate("rect", xmin=30.8, xmax=34.2, ymin=-Inf, ymax=Inf, alpha=0.2, fill="olivedrab") +
  geom_point(aes(time, Cases, color = "Monthly reported cases")) +
  geom_line(aes(time, Cases, color = "Monthly reported cases", linetype = "Monthly reported cases")) +
  geom_point(aes(time, est_Cases, color = "Estimated untreated number of cases")) +
  geom_line(aes(time, est_Cases, color = "Estimated untreated number of cases", linetype = "Estimated untreated number of cases")) +
  geom_ribbon(aes(x=time, ymin=est_lo, ymax=est_hi), fill = "steelblue", alpha=0.2) +
  theme_bw() + labs(color="", linetype="", x="", y="") +
  scale_y_continuous(limits = c(-30, 1200), breaks = seq(0, 1200, 400)) +
  scale_x_continuous(breaks = x.breaks[1:7], labels = x.labs[1:7], expand = c(0.03, 0.01)) +
  scale_linetype_manual(values=c("solid", "dashed"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) +
  scale_color_manual(values=c("black", "steelblue4"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) +
  facet_grid(year.lab ~ mod.lab) + my.theme +
  theme(axis.text = element_text(size = 30), strip.text = element_text(size = 34, face = "bold"),
        legend.text = element_text(size = 34), legend.key.size = unit(4, "cm"))
ggsave("Figures/Alternative results.png", width = 32, height = 15)
