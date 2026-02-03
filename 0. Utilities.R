# devtools::install_github("SwissTPH/VivaxModelR")
library(VivaxModelR)
library(imputeTS)
library(foreach)
library(fixest)
library(broom)
library(zoo)
library(tidyverse)
library(data.table)
library(kableExtra)
library(scales)
library(ggsci)
library(patchwork)
library(ggpubr)
#######################################################################################################################################
no_intervention <- list(list(intervention_name="untreated", "alpha.new"=NA, "beta.new"=NA, "omega.new"=NA, "rho.new"=NA ))
prop_import <- 26/297 # proportion of imported cases
alpha <- 0.468 # proportion of effective treated cases, 0 if no control
beta <- 0.513 # proportion of radical cure, 0 if no control
rho <- 0.87 # reporting rate, usually greater than alpha i.e., all treated cases are reported
omega <- omega.untrt <- 1
f <- 1/72; gamma <- 1/223; r <- 1/60
maxtime <- 30
x.labs <- c("Jul-19", "Jan-20", "Jul-20", "Jan-21", "Jul-21", "Jan-22", "Jul-22", "Dec-22")
# x.labs.short <- c("Jan-19", "Jan-20", "Jan-21", "Jan-22")
x.breaks <- c(seq(1, 42, 6), 42)
# x.breaks.short <- c(1, 13, 25, 37)
my.theme <- theme(panel.grid.minor = element_blank(),
                  strip.text = element_text(size = 20, face = "bold"),
                  axis.text = element_text(size = 20),
                  axis.title = element_text(size = 20, face = "bold"),
                  legend.text = element_text(size = 20),
                  legend.position = "bottom",
                  legend.title = element_blank(),
                  legend.background = element_rect(fill = NA, colour = NA),
                  legend.key.size = unit(2, "cm"))
#######################################################################################################################################
find_h <- function(lambda_target, alpha, beta, rho, omega, delta,
                   prop_import, h_lo = 1e-9, h_hi = 1e-2) {
  f <- function(h) {
    out <- calibrate_vivax_equilibrium(
      data.frame(h = h, prop_import = prop_import, alpha = alpha, beta = beta, rho = rho, omega = omega, delta = delta, rho2 = 1),
      return.all = TRUE
    )
    out$lambda[1] - lambda_target
  }
  uniroot(f, c(h_lo, h_hi), tol = .Machine$double.eps / 100)$root
}

find_omega <- function(lambda_target, h, alpha, beta, rho, delta,
                       prop_import, omega_lo = 0, omega_hi = 1) {
  f <- function(omega) {
    out <- calibrate_vivax_equilibrium(
      data.frame(h = h, prop_import = prop_import, alpha = alpha, beta = beta, rho = rho, omega = omega, delta = delta, rho2 = 1),
      return.all = TRUE
    )
    out$lambda[1] - lambda_target
  }
  tryCatch(uniroot(f, c(omega_lo, omega_hi), tol = .Machine$double.eps / 100)$root, 
           error=function(e) 1)
}

add_month <- function(begin_month, add_month) {
  end_month <- as.character(as.numeric(begin_month) + add_month)
  year <- as.numeric(substr(end_month, 1, 4)) + 1
  month <- as.numeric(substr(end_month, 5, 6)) - 12
  if (month > 0) {
    end_month <- ifelse(month >= 10, paste0(year, month),
                        paste0(year, "0", month))
  }
  return(end_month)
}

add_quarter <- function(begin_quarter, add_quarter) {
  year <- as.numeric(substr(begin_quarter, 1, 4))
  start <- as.numeric(substr(begin_quarter, 6, 6))
  end <- start + add_quarter
  if (end > 4) {
    year <- year + 1
    end <- end - 4
  }
  
  return(paste0(year, "Q", end))
}

bias_correction <- function(df.model, faci) {
  var <- 0
  tryCatch({
    lambda.fit <- glm(lambda ~ -1 + factor(id) + est + post + did, family = poisson(), data = df.model)
    dispersion <- sum(residuals(lambda.fit, type = "pearson")^2) / df.residual(lambda.fit)
    vcov <- vcov(lambda.fit, dispersion = dispersion)
    covariances <- vcov[paste0("factor(id)", faci), "estTRUE"] + vcov[paste0("factor(id)", faci), "postTRUE"] + vcov["estTRUE", "postTRUE"]
    var <-  diag(vcov)[paste0("factor(id)", faci)] + diag(vcov)["estTRUE"] + diag(vcov)["postTRUE"] +  +2*covariances
  },
  error = function(e) e)
  return(var)
}

print.CI <- function(coef, lo, hi, sig=FALSE) {
  out <- sprintf(paste0("%s (%s, %s)"), coef, lo, hi)
  if (sig) out <- sprintf(paste0("%s* (%s, %s)"), coef, lo, hi)  # kable bold text + stars for statistical significance
  return(out)
}

bf <- function(x) sprintf("\\textbf{%s}", x)
#######################################################################################################################################
calculate_counterfactuals <- function(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, boot, prop_eff_trt, reporting, save) {
  filename <- paste0("Temp/", unique(df.in$Strata2022), "/", ctl.start, "_", est.start, ".rds")
  if (!is.null(boot)) filename <- paste0("Temp/",unique(df.in$Strata2022), "/Boot/", ctl.start, "_", est.start, "_boot", boot, ".rds")
  if (prop_eff_trt != 0.468) { filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity alpha=", prop_eff_trt, "/", ctl.start, "_", est.start, ".rds"); alpha <- prop_eff_trt }
  if (reporting != 0.87) { filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity rho=", reporting, "/", ctl.start, "_", est.start, ".rds"); rho <- reporting }
  if ((!is.null(boot)) & (prop_eff_trt != 0.468)) filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity alpha=", prop_eff_trt, "/Boot/", ctl.start, "_", est.start, "_boot", boot, ".rds")
  if ((!is.null(boot)) & (reporting != 0.87)) filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity rho=", reporting, "/Boot/", ctl.start, "_", est.start, "_boot", boot, ".rds")
  
  if (file.exists(filename) & (save)) {
    df.tmp <- readRDS(filename)
  } else {
    est.list <- df.in %>% filter(Period >= est.start, Period <= est.end) %>% pull(Period) %>% unique() %>% sort()
    ctl.list <- df.in %>% filter(Period >= ctl.start, Period <= ctl.end) %>% pull(Period) %>% unique() %>% sort()
    
    df.tmp <- data.frame()
    for (time in 1:length(est.list)) {
      est.period <- est.list[time]
      ctl.period <- ctl.list[time]
      
      est.df <- df.in %>% filter((Period==est.period) | (Quarter %in% est.ref)) %>%
        dplyr::select(id, Period, Quarter, Population, delta, I, h ,Cases, lambda) %>%
        mutate(est = TRUE, post = (Period==est.period), did = est * post)
      
      ctl.df <- df.in %>% filter((Period==ctl.period) | (Quarter %in% ctl.ref)) %>%
        dplyr::select(id, Period, Quarter, Population, delta, I, h, Cases, lambda) %>%
        mutate(est = FALSE, post = (Period==ctl.period), did = est * post)
      
      df.model <- rbind(ctl.df, est.df)
      
      for (faci in unique(df.in$id)) {
        lambda.fit <- glm(lambda ~ -1 + est + post + did, family=poisson(), data=df.model %>% filter(id==faci))
        lCases.fit <- glm(Cases ~ -1 + est + post + did, family=poisson(), data=df.model %>% filter(id==faci) %>% mutate(Cases=Cases+1))
        Cases.fit <- lm(Cases ~ -1 + est + post + did, data=df.model %>% filter(id==faci))
        var <- bias_correction(df.model, faci)
        
        df.untrt <- df.model %>% filter(id==faci, did==1) %>% mutate(did = 0)
        df.untrt <- df.untrt %>%
          mutate(rho = rho, alpha = alpha, beta = beta, omega = omega, h.obs = h,
                 lambda.untrt = predict(lambda.fit, df.untrt, type = "response"), # find untreated lambda
                 inc_Cases = predict(Cases.fit, df.untrt), # find untreated case
                 loginc_Cases = predict(lCases.fit, df.untrt, type = "response"), # find untreated log case
                 h = suppressMessages(find_h(lambda.untrt, alpha, beta, rho, omega, delta, prop_import))) # find untreated h
        
        omega.trt <- suppressMessages(find_omega(df.untrt$lambda.untrt, df.untrt$h.obs, alpha, beta, rho, df.untrt$delta, prop_import))
        sim.untrt <- suppressMessages(simulate_vivax_interventions(
          df = df.untrt %>% mutate(lambda = lambda.untrt, I = h / lambda.untrt / (maxtime/30)),
          intervention_list = no_intervention, year = FALSE, maxtime = maxtime)) %>% 
          filter(time > 0)
        
        df.untrt <- df.untrt %>% mutate(omega.trt = omega.trt, var = var, 
                                        lambda_Cases = sum(sim.untrt$h)/maxtime*30 * Population / exp(var/2)) %>%
          dplyr::select(-est, -post, -did)
        
        df.tmp <- rbind(df.tmp, df.untrt)
      }
    }
    if (save) saveRDS(df.tmp, filename)
  }
  if (reporting != 0.87) df.tmp$Cases <- df.tmp$Cases / 0.87 * reporting # convert reported case to the same scale
  return(df.tmp)
}

back_propagate <- function(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref,
                           boot = NULL, prop_eff_trt = 0.468, reporting = 0.87) {
  # fit case and lambda models at individual facility level
  out <- calculate_counterfactuals(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, boot, prop_eff_trt, reporting, save = TRUE)

  # fit log case model at an aggregated level
  df.agg <- df.in %>% group_by(Strata2022, Period) %>%
    summarise(id=unique(df.in$Strata2022), Cases=sum(Cases), Population=sum(Population), alpha=mean(alpha), beta=mean(beta), 
              rho=mean(rho), rho2=mean(rho2), omega=mean(omega), delta=mean(delta), I=sum(I), lambda=mean(lambda)) %>%
    mutate(h = Cases / Population / 30, # Calculate incidence. Convert to a daily scale
           Year = as.numeric(substr(Period, 1, 4)), Month = as.numeric(substr(Period, 5, 6)),
           Quarter = ifelse(Month %in% 1:3, 1, ifelse(Month %in% 4:6, 2, ifelse(Month %in% 7:9, 3, 4))),
           Quarter = paste0(Year, "Q", Quarter), lambda = ifelse(lambda < 0, NA, lambda)) %>% ungroup()
  out.loginc <- calculate_counterfactuals(df.agg, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, boot, prop_eff_trt, reporting, save = FALSE)
  
  out.summ <- out %>% group_by(Quarter, Period) %>% 
    summarise(omega.trt = mean(omega.trt), var = mean(var), Population = sum(Population),
              lambda = mean(lambda), lambda.untrt = mean(lambda.untrt),
              Cases = sum(Cases), inc_Cases = sum(inc_Cases), lambda_Cases = sum(lambda_Cases)) %>%
    ungroup() %>% arrange(Period) %>% mutate(loginc_Cases = as.vector(out.loginc$loginc_Cases), time = 1:n()) %>% 
    filter(Period <= "202212")
  
  return(out.summ)
}

pred_forward <- function(df.in, est.start, est.end, est.ref, ctl.start, ctl.end, ctl.ref, prop_eff_trt=0.468, reporting=0.87, maxtime=90) {
  filename <- paste0("Temp/", unique(df.in$Strata2022), "/", ctl.start, "_", est.start, "_rolling", maxtime, "days.rds")
  if (prop_eff_trt != 0.468) { filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity alpha=", prop_eff_trt, "/", ctl.start, "_", est.start, ".rds"); alpha <- prop_eff_trt }
  if (reporting != 0.87) { filename <- paste0("Temp/",unique(df.in$Strata2022), "/Sensitivity rho=", reporting, "/", ctl.start, "_", est.start, ".rds"); rho <- reporting }

  if (file.exists(filename)) {
    df.tmp <- readRDS(filename)
  } else {
    est.list <- df.in %>% filter(Period >= est.start, Period <= est.end) %>% pull(Period) %>% unique() %>% sort()
    ctl.list <- df.in %>% filter(Period >= ctl.start, Period <= ctl.end) %>% pull(Period) %>% unique() %>% sort()
    
    df.tmp <- data.frame()
    for (time in 1:length(est.list)) {
      est.period <- est.list[time]
      ctl.period <- ctl.list[time]
      
      est.df <- df.in %>% filter((Period==est.period) | (Quarter %in% est.ref)) %>%
        dplyr::select(id, Period, Quarter, Population, delta, I, h ,Cases, lambda) %>%
        mutate(est = TRUE, post = (Period==est.period), did = est * post)
      
      ctl.df <- df.in %>% filter((Period==ctl.period) | (Quarter %in% ctl.ref)) %>%
        dplyr::select(id, Period, Quarter, Population, delta, I, h, Cases, lambda) %>%
        mutate(est = FALSE, post = (Period==ctl.period), did = est * post)
      
      df.model <- rbind(ctl.df, est.df)
      
      for (faci in unique(df.in$id)) {
        lambda.fit <- glm(lambda ~ -1 + est + post + did, family=poisson(), data=df.model %>% filter(id==faci))
        lCases.fit <- glm(Cases ~ -1 + est + post + did, family=poisson(), data=df.model %>% filter(id==faci) %>% mutate(Cases=Cases+1))
        Cases.fit <- lm(Cases ~ -1 + est + post + did, data=df.model %>% filter(id==faci))
        var <- as.numeric(bias_correction(df.model, faci))
        
        df.untrt <- df.model %>% filter(id==faci, did==1) %>% mutate(did = 0)
        df.untrt <- df.untrt %>%
          mutate(rho = rho, alpha = alpha, beta = beta, omega = omega, h.obs = h,
                 lambda.untrt = predict(lambda.fit, df.untrt, type = "response"), # find untreated lambda
                 inc_Cases = predict(Cases.fit, df.untrt), # find untreated case
                 loginc_Cases = predict(lCases.fit, df.untrt, type = "response"), # find untreated log case
                 h = suppressMessages(find_h(lambda.untrt, alpha, beta, rho, omega, delta, prop_import))) # find untreated h
        
        omega.trt <- suppressMessages(find_omega(df.untrt$lambda.untrt, df.untrt$h.obs, alpha, beta, rho, df.untrt$delta, prop_import))
        sim.untrt <- suppressMessages(simulate_vivax_interventions(
          df = df.untrt %>% mutate(lambda = lambda.untrt, I = h / lambda.untrt / (maxtime/30)),
          intervention_list = no_intervention,
          year = FALSE, maxtime = maxtime)) %>% 
          filter(time > 0) %>%
          mutate(month = ceiling(time / 30)) %>%
          group_by(id, month) %>%
          summarise(h = sum(h))
        
        out <- data.frame(id = sim.untrt$id, Period = c(est.period, add_month(est.period,1), add_month(est.period, 2)),
                          omega.trt = omega.trt, var = var,
                          lambda_Cases = sim.untrt$h * maxtime * df.untrt$Population / exp(var/2))
        
        df.tmp <- rbind(df.tmp, out)
      }
    }
    saveRDS(df.tmp, filename)
  }
  if (reporting != 0.87) df.tmp$Cases <- df.tmp$Cases / 0.87 * reporting # convert reported case to the same scale
  return(df.tmp)
}

boot_summarize <- function(df.in, ctl.year, Stratum, prop_eff_trt = 0.468, reporting = 0.87, main = TRUE) {
  if (ctl.year == "2021") {
    ctl.start <- "202104"; ctl.end <- "202204"; ctl.ref <- "2020Q4"
  } else if (ctl.year == "2020") {
    ctl.start <- "202004"; ctl.end <- "202104"; ctl.ref <- "2019Q4"
  }
  
  filename <- paste0("Temp/", Stratum, "/boot.out", ctl.year, ".rds")
  if (prop_eff_trt != 0.468) filename <- paste0("Temp/", Stratum, "/Sensitivity alpha=", prop_eff_trt, "/boot.out", ctl.year, ".rds")
  if (reporting != 0.87) filename <- paste0("Temp/", Stratum, "/Sensitivity rho=", reporting, "/boot.out", ctl.year, ".rds")
  
  if (main) { # main analysis
    mean.df <- back_propagate(df.in, "202204", "202304", "2021Q4", ctl.start, ctl.end, ctl.ref) %>%
      mutate(inc_Cases = round(inc_Cases), loginc_Cases = round(loginc_Cases), lambda_Cases = round(lambda_Cases)) %>%
      dplyr::select(Quarter, Period, inc_Cases, loginc_Cases, lambda_Cases)
    
    boot.summ <- readRDS(filename) %>% group_by(Quarter, Period) %>%
      summarise(inc_lo = quantile(inc_Cases, 0.025, na.rm = T), inc_hi = quantile(inc_Cases, 0.975, na.rm = T),
                loginc_lo = quantile(loginc_Cases, 0.025, na.rm = T), loginc_hi = quantile(loginc_Cases, 0.975, na.rm = T),
                lambda_lo = quantile(lambda_Cases, 0.025, na.rm = T), lambda_hi = quantile(lambda_Cases, 0.975, na.rm = T))
    
    df.summ <- df.in %>% group_by(Quarter, Period) %>%
      summarise(Cases = sum(Cases)) %>%
      merge(mean.df, by = c("Quarter", "Period"), all.x = TRUE) %>%
      merge(boot.summ, by = c("Quarter", "Period"), all.x = TRUE) %>%
      filter(Period <= "202212") %>% arrange(Period) %>%
      mutate(time = 1:n(), ctl.year = ctl.year,
             inc_Cases = ifelse(Period == "202203", Cases, inc_Cases), inc_lo = ifelse(Period <= "202203", inc_Cases, inc_lo), inc_hi = ifelse(Period <= "202203", inc_Cases, inc_hi),
             loginc_Cases = ifelse(Period == "202203", Cases, loginc_Cases), loginc_lo = ifelse(Period <= "202203", loginc_Cases, loginc_lo), loginc_hi = ifelse(Period <= "202203", loginc_Cases, loginc_hi),
             lambda_Cases = ifelse(Period == "202203", Cases, lambda_Cases), lambda_lo = ifelse(Period <= "202203", lambda_Cases, lambda_lo), lambda_hi = ifelse(Period <= "202203", lambda_Cases, lambda_hi))
  } else {
    mean.df <- back_propagate(df.in, "202204", "202304", "2021Q4", ctl.start, ctl.end, ctl.ref, prop_eff_trt=prop_eff_trt, reporting=reporting) %>% 
      filter(Period <= "202212") %>% group_by(Quarter) %>% 
      summarise(Cases = sum(round(Cases)), inc_Cases = sum(round(inc_Cases)), lambda_Cases = sum(round(lambda_Cases)))
    
    if ((prop_eff_trt==0.468) & (reporting==0.87)) filename <- paste0("Temp/", Stratum, "/boot.out", ctl.year, ".rds") # main analysis
    boot.in <- readRDS(filename)
    boot.summ <- boot.in %>% filter(Period <= "202212") %>% group_by(Quarter, sim) %>%
      summarise(inc_Cases = sum(inc_Cases), loginc_Cases = sum(loginc_Cases), lambda_Cases = sum(lambda_Cases)) %>%
      summarise(inc_lo = round(quantile(inc_Cases, 0.025, na.rm = T)), inc_hi = round(quantile(inc_Cases, 0.975, na.rm = T)),
                loginc_lo = quantile(loginc_Cases, 0.025, na.rm = T), loginc_hi = quantile(loginc_Cases, 0.975, na.rm = T),
                lambda_lo = round(quantile(lambda_Cases, 0.025, na.rm = T)), lambda_hi = round(quantile(lambda_Cases, 0.975, na.rm = T))) %>%
      merge(mean.df, by = "Quarter") %>% dplyr::select(Quarter, Cases, lambda_Cases, lambda_lo, lambda_hi)
    
    total <- boot.in %>% filter(Period >= "202204", Period <= "202212") %>% group_by(sim) %>% 
      summarise(inc_Cases = sum(inc_Cases), loginc_Cases = sum(loginc_Cases), lambda_Cases = sum(lambda_Cases)) %>% ungroup() %>%
      summarise(Quarter = bf("Total"), inc_lo = round(quantile(inc_Cases, 0.025)), inc_hi = round(quantile(inc_Cases, 0.975)),
                loginc_lo = round(quantile(loginc_Cases, 0.025)), loginc_hi = round(quantile(loginc_Cases, 0.975)),
                lambda_lo = round(quantile(lambda_Cases, 0.025)), lambda_hi = round(quantile(lambda_Cases, 0.975))) %>%
      mutate(Cases = sum(mean.df$Cases), lambda_Cases = sum(mean.df$lambda_Cases)) %>%
      dplyr::select(Quarter, Cases, lambda_Cases, lambda_lo, lambda_hi)
    
    df.summ <- rbind(boot.summ, total) %>%
      mutate(prop_eff_trt = prop_eff_trt, reporting = reporting,
             lambda_sig = (lambda_lo>Cases)|(lambda_hi<Cases),
             lambda_CI = ifelse(lambda_sig, print.CI(lambda_Cases-Cases, lambda_lo-Cases, lambda_hi-Cases, sig=T),
                                print.CI(lambda_Cases-Cases, lambda_lo-Cases, lambda_hi-Cases)),
             Cases = ifelse(Quarter==bf("Total"), bf(Cases), Cases),
             lambda_CI = ifelse(Quarter==bf("Total"), bf(lambda_CI), lambda_CI)) %>%
      dplyr::select(prop_eff_trt, reporting, Quarter, lambda_CI)
  }
  
  return(df.summ)
}

RMSE_summarize <- function(df.in, years_ago, by_stratum = FALSE) {
  if (years_ago == 1) {
    df2019 <- back_propagate(df.in, "201901", "202112", "2018Q4", "201801", "202012", "2017Q4")
    df2020 <- back_propagate(df.in, "202001", "202112", "2019Q4", "201901", "202012", "2018Q4")
    df2021 <- back_propagate(df.in, "202101", "202112", "2020Q4", "202001", "202012", "2019Q4")
  } else if (years_ago == 2) {
    df2019 <- back_propagate(df.in, "201901", "202112", "2018Q4", "201701", "201912", "2016Q4")
    df2020 <- back_propagate(df.in, "202001", "202112", "2019Q4", "201801", "201912", "2017Q4")
    df2021 <- back_propagate(df.in, "202101", "202112", "2020Q4", "201901", "201912", "2018Q4")
  }
  
  df.RMSE <- rbind(df2019, df2020, df2021) %>%
    filter(Period >= "201907", Period <= "202112") %>%
    group_by(Period) %>%
    summarise(Population = mean(Population), Cases = mean(Cases), lambda.obs = mean(lambda), lambda.untrt = mean(lambda.untrt),
              inc_Cases = mean(inc_Cases), loginc_Cases = mean(loginc_Cases), lambda_Cases = mean(lambda_Cases)) %>%
    mutate(time=1:n())
  
  return(df.RMSE)
}

table_summarize <- function(Stratum) {
  df.in <- readRDS("Temp/df.out.rds") %>% filter(Strata2022 == Stratum) %>%
    mutate(Year = as.numeric(substr(Period, 1, 4)),
           Month = as.numeric(substr(Period, 5, 6)),
           Quarter = ifelse(Month %in% 1:3, 1, 
                            ifelse(Month %in% 4:6, 2,
                                   ifelse(Month %in% 7:9, 3, 4))),
           Quarter = paste0(Year, "Q", Quarter),lambda = ifelse(lambda < 0, NA, lambda))
  pop <- sum(df.in$Population[df.in$Period == "202204"])
  boot.in <- readRDS(paste0("Temp/", Stratum, "/boot.out2021.rds"))
  nsim <- sum(boot.in$time==1)
  boot.in$sim <- rep(1:nsim, each = max(boot.in$time))
  ##################################################################################################################
  mean2021 <- back_propagate(df.in, "202204", "202304", "2021Q4", "202104", "202204", "2020Q4") %>%
    mutate(lambda = lambda * omega.trt, inc_Cases = round(inc_Cases), 
           lambda_Cases = round(lambda_Cases), RR = (lambda / lambda.untrt)^(30/2)) %>%
    filter(Period >= "202204", Period <= "202212") %>% group_by(Quarter) %>%
    summarise(Cases=sum(Cases), inc_Cases=sum(inc_Cases), lambda_Cases=sum(lambda_Cases), RR=round(prod(RR), 2))
  
  boot.summ <- boot.in %>% filter(Period >= "202204", Period <= "202212") %>% group_by(Quarter, sim) %>%
    summarise(lambda = mean(lambda*omega.trt), inc_Cases = sum(inc_Cases), lambda_Cases = sum(lambda_Cases)) %>%
    group_by(Quarter) %>%
    summarise(inc_lo = round(quantile(inc_Cases, 0.025)), inc_hi = round(quantile(inc_Cases, 0.975)),
              lambda_lo = round(quantile(lambda_Cases, 0.025)), lambda_hi = round(quantile(lambda_Cases, 0.975))) %>%
    merge(mean2021, by = c("Quarter"), all.x = TRUE)
    
  total <- boot.in %>% filter(Period >= "202204", Period <= "202212") %>% 
    group_by(sim) %>%
    summarise(lambda = mean(lambda*omega.trt), inc_Cases = sum(inc_Cases), lambda_Cases = sum(lambda_Cases)) %>%
    ungroup() %>%
    summarise(Quarter = bf("Total"), inc_lo = round(quantile(inc_Cases, 0.025)), inc_hi = round(quantile(inc_Cases, 0.975)),
              lambda_lo = round(quantile(lambda_Cases, 0.025)), lambda_hi = round(quantile(lambda_Cases, 0.975))) %>%
    mutate(Cases = sum(mean2021$Cases), inc_Cases = sum(mean2021$inc_Cases), lambda_Cases = sum(mean2021$lambda_Cases), 
           RR = round(prod(mean2021$RR), 2))
  
  out <- rbind(boot.summ, total) %>%
    mutate(Stratum = paste0(Stratum, " (", format(pop, big.mark=","), ")"),
           lambda_per1K = round((lambda_Cases-Cases) / pop * 1000, 2),
           lambda_sig = (lambda_lo>Cases)|(lambda_hi<Cases),
           lambda_CI = ifelse(lambda_sig, print.CI(lambda_Cases-Cases, lambda_lo-Cases, lambda_hi-Cases, sig=T),
                              print.CI(lambda_Cases-Cases, lambda_lo-Cases, lambda_hi-Cases)),
           # lambda_per1K = ifelse(Quarter==bf("Total"), bf(round(lambda_per1K / 3 * 4, 2)), lambda_per1K),
           lambda_per1K = ifelse(Quarter==bf("Total"), bf(lambda_per1K), lambda_per1K),
           RR = ifelse(Quarter==bf("Total"), bf(format(RR, nsmall = 2)), format(RR, nsmall=2)),
           Cases = ifelse(Quarter==bf("Total"), bf(Cases), Cases),
           lambda_CI = ifelse(Quarter==bf("Total"), bf(lambda_CI), lambda_CI)) %>%
    dplyr::select(Stratum, Quarter, Cases, lambda_CI, lambda_per1K, RR) %>%
    arrange(Quarter)
  
  return(out)
}

simulate_lambda_path <- function(lambda_vec, init) {
  sim_all <- NULL

  for (m in seq_along(lambda_vec)) {
    dfm <- data.frame(
      id = 1,
      # new segment parameters used DURING this month:
      lambda   = lambda_vec[m],
      alpha.new = alpha, beta.new = beta, omega.new = omega, rho.new = 1, # make reporting rate = 1
      delta.new = 0, delta = 0,
      # "old" (baseline-at-calibration) fields — we copy the same values since there's no calibration
      alpha.old = alpha, beta.old = beta, omega.old = omega, rho.old = 1
    )
    
    sim_m <- simulate_from_data(
      df = dfm,
      from_equilibrium = FALSE,          # <-- pure simulation from provided state
      initial_states   = init,
      maxtime = 30,
      year = FALSE
    )
    
    # update the initial state for the next month
    last <- sim_m[sim_m$time == max(sim_m$time), ]
    init <- data.frame(
      id = last$id,
      Il_init  = last$Il,  I0_init  = last$I0,
      Sl_init  = last$Sl,  S0_init  = last$S0,
      h_init   = last$h,   hr_init  = last$hr,
      hl_init  = last$hl,  hh_init  = last$hh,  hhl_init = last$hhl
    )
    
    
    # S(t) and R(t)
    Rc <- get_rc_vivax(lambda_vec[m], alpha=alpha, beta=beta, omega=omega, f=f, gamma=gamma,r=r)
    R0 <- get_r0_vivax(lambda_vec[m], f=f, gamma=gamma,r=r)

    sim_summ <- sim_m %>%
      filter(time != 0) %>%
      mutate(month = m, S = S0+Sl, Rc = Rc, R0 = R0, lambda = lambda_vec[m]) %>%
      group_by(month) %>%
      summarise(S = mean(S), Rc = mean(Rc), R0 = mean(R0), lambda = mean(lambda), 
                h = sum(h), incidence = sum(incidence))
    
    sim_all <- rbind(sim_all, sim_summ)
  }
  
  sim_all
}
