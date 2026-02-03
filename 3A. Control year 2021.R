rm(list = ls())
setwd("~/Library/CloudStorage/Dropbox/Research/Laos Malaria")
source("0. Utilities.R")
est.start <- "202204"; est.end=add_month(est.start, 12); est.ref <- "2021Q4"
ctl.start <- "202104"; ctl.end=add_month(ctl.start, 12); ctl.ref <- "2020Q4"
##################################################################################################################
df.in <- readRDS("Temp/df.out.rds") %>% 
  mutate(Year = as.numeric(substr(Period, 1, 4)), Month = as.numeric(substr(Period, 5, 6)),
         Quarter = ifelse(Month %in% 1:3, 1, 
                          ifelse(Month %in% 4:6, 2,
                                 ifelse(Month %in% 7:9, 3, 4))),
         Quarter = paste0(Year, "Q", Quarter), lambda = ifelse(lambda < 0, NA, lambda)) %>%
  filter(Strata2022 == "Stratum 4")
##################################################################################################################
df.out <- back_propagate(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref)
##################################################################################################################
df.summ <- df.in %>% 
  filter(Period >= "201907", Period < est.start) %>%
  group_by(Quarter, Period) %>%
  summarise(Cases = sum(Cases)) %>%
  rbind(df.out) %>%
  ungroup() %>% arrange(Period) %>%
  mutate(time=1:n())
##################################################################################################################
sum(df.summ$lambda_Cases - df.summ$Cases, na.rm = T)
sum(df.summ$loginc_Cases - df.summ$Cases, na.rm = T)
sum(df.summ$inc_Cases - df.summ$Cases, na.rm = T)

mean(df.summ$lambda_Cases - df.summ$Cases, na.rm = T)
mean(df.summ$loginc_Cases - df.summ$Cases, na.rm = T)
mean(df.summ$inc_Cases - df.summ$Cases, na.rm = T)
##################################################################################################################
ggplot(df.summ) +
  annotate("rect", xmin=24.9, xmax=28.9, ymin=-Inf, ymax=Inf, alpha=0.3, fill="steelblue") +
  # annotate("text", label = "Mass\ndistribution", x=26.9, y = 800, size = 5) +
  geom_point(aes(time, Cases, color = "Observed")) +
  geom_line(aes(time, Cases, color = "Observed")) +
  geom_point(aes(time, inc_Cases, color = "Case Model")) +
  geom_line(aes(time, inc_Cases, color = "Case Model"), linetype = "dashed") +
  geom_point(aes(time, loginc_Cases, color = "Log Case Model")) +
  geom_line(aes(time, loginc_Cases, color = "Log Case Model"), linetype = "dashed") +
  # geom_ribbon(aes(x=time, ymin=inc_lo, ymax=inc_hi), fill = "gray", alpha=0.4) +
  geom_point(aes(time, lambda_Cases, color = "Lambda Model")) +
  geom_line(aes(time, lambda_Cases, color = "Lambda Model"), linetype = "dashed") +
  # geom_ribbon(aes(x=time, ymin=lambda_lo, ymax=lambda_hi), fill = "red3", alpha=0.1) +
  theme_bw() + xlab("") + ylab("Number of cases") +
  ggtitle("Stratum 4: Observed vs. Estimated untreated caseload with 95% confidence intervals") +
  # scale_y_continuous(limits = c(0, 800), breaks = seq(0, 800, 200)) +
  scale_x_continuous(
    breaks = seq(1, max(df.summ$time), 2),
    labels = sort(unique(df.summ$Period))[c(TRUE, FALSE)],
    expand = c(0.02, 0.02)
  ) +
  scale_color_manual(name = element_blank(),
                     values = c("Observed" = "black",
                                "Calibration" = "steelblue3",
                                "Case Model" = "black",
                                "Log Case Model" = "olivedrab3",
                                "Lambda Model" = "red3"),
                     breaks = c( "Observed", "Case Model", "Log Case Model", "Lambda Model")) + 
  theme(panel.grid.minor = element_blank(),
        legend.position = c(0.01, 0.9),
        legend.justification = c("left", "bottom"),
        legend.background = element_rect(fill = NA, colour = NA),
        legend.text = element_text(size = 14),
        legend.key.size = unit(1.5, "cm")) + 
  guides(color = guide_legend(ncol = 4))
ggsave("Figures/Stratum aggreagated.png", width = 10, height = 6)
