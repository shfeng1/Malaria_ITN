rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)),
         Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, 
                          ifelse(Month %in% 4:6, 2,
                                 ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda))
##################################################################################################################
df.pre.S3 <- RMSE_summarize(df.in %>% filter(Strata2022=="Stratum 3"), years_ago=1) %>% 
  mutate(Stratum = "(b) Stratum 3", est_lo=NA, est_hi=NA, est_Cases=lambda_Cases) %>% 
  dplyr::select(Stratum, Period, Cases, est_lo, est_hi, est_Cases)
df.post.S3 <- boot_summarize(df.in %>% filter(Strata2022=="Stratum 3"), "2021", "Stratum 3") %>%
  mutate(Stratum = "(b) Stratum 3", est_Cases = lambda_Cases, est_lo = lambda_lo, est_hi = lambda_hi) %>%
  dplyr::select(Stratum, Period, Cases, est_lo, est_hi, est_Cases) %>% filter(Period >= "202201")
df.S3 <- rbind(df.pre.S3, df.post.S3) %>% arrange(Period) %>% mutate(time = 1:n())

df.pre.S4 <- RMSE_summarize(df.in %>% filter(Strata2022=="Stratum 4"), years_ago=1) %>% 
  mutate(Stratum = "(a) Stratum 4", est_lo=NA, est_hi=NA, est_Cases=lambda_Cases) %>% 
  dplyr::select(Stratum, Period, Cases, est_lo, est_hi, est_Cases)
df.post.S4 <- boot_summarize(df.in %>% filter(Strata2022=="Stratum 4"), "2021", "Stratum 4") %>%
  mutate(Stratum = "(a) Stratum 4", est_Cases = lambda_Cases, est_lo = lambda_lo, est_hi = lambda_hi) %>%
  dplyr::select(Stratum, Period, Cases, est_lo, est_hi, est_Cases) %>% filter(Period >= "202201")
df.S4 <- rbind(df.pre.S4, df.post.S4) %>% arrange(Period) %>% mutate(time = 1:n())
##################################################################################################################
# graph main results
ggplot(rbind(df.S3, df.S4)) +
  annotate("rect", xmin=30.8, xmax=34.2, ymin=-Inf, ymax=Inf, alpha=0.2, fill="olivedrab") +
  geom_point(aes(time, Cases, color = "Monthly reported cases")) +
  geom_line(aes(time, Cases, color = "Monthly reported cases", linetype = "Monthly reported cases")) +
  geom_point(aes(time, est_Cases, color = "Estimated untreated number of cases")) +
  geom_line(aes(time, est_Cases, color = "Estimated untreated number of cases", linetype = "Estimated untreated number of cases")) +
  geom_ribbon(aes(x=time, ymin=est_lo, ymax=est_hi), fill = "steelblue", alpha=0.2) +
  theme_bw() + labs(color="", linetype="", x="", y="") +
  scale_y_continuous(limits = c(0, NA)) +
  scale_x_continuous(breaks = x.breaks, labels = x.labs, expand = c(0.03, 0.03)) +
  scale_linetype_manual(values=c("solid", "dashed"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) +
  scale_color_manual(values=c("black", "steelblue4"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) +
  facet_grid(Stratum ~ ., scales = "free_y") + my.theme
ggsave("Figures/Main results.png", width = 18, height = 14)
##################################################################################################################
# graph Stratum 4 only
ggplot(df.S4) +
  annotate("rect", xmin=30.8, xmax=34.2, ymin=-Inf, ymax=Inf, alpha=0.2, fill="olivedrab") +
  geom_point(aes(time, Cases, color = "Monthly reported cases")) +
  geom_line(aes(time, Cases, color = "Monthly reported cases", linetype = "Monthly reported cases")) +
  geom_point(aes(time, est_Cases, color = "Estimated untreated number of cases")) +
  geom_line(aes(time, est_Cases, color = "Estimated untreated number of cases", linetype = "Estimated untreated number of cases")) +
  geom_ribbon(aes(x=time, ymin=est_lo, ymax=est_hi), fill = "steelblue", alpha=0.2) +
  theme_bw() + labs(color="", linetype="", x="", y="") +
  scale_y_continuous(limits = c(0, NA)) +
  scale_x_continuous(breaks = x.breaks, labels = x.labs, expand = c(0.03, 0.03)) +
  scale_linetype_manual(values=c("solid", "dashed"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) +
  scale_color_manual(values=c("black", "steelblue4"), breaks = c("Monthly reported cases", "Estimated untreated number of cases"), labels = c("Monthly reported cases", "Estimated untreated number of cases")) + 
  my.theme
ggsave("Figures/S4 results.png", width = 16, height = 8)
