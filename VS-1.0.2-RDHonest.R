## Vitals Sandbox
## 0.7 RDHonest analysis  
## Version 1. RDHonest analysis for all covariates, all outcomes.
## Nick Cardamone
## Date: 8/08/2025
## Last updated: 8/08/2025
# Partition Analyitcal Datasets

library(parquetize)
library(dplyr)
library(arrow)
library(RDHonest)
library(rddensity)
library(rdrobust)
library(ggplot2)
library(scales)


# Generate plot with RDHonest bindwidth and fit
plot_rdhonest_avg <- function(dat, c, yvar, cov = "year", clow, chigh) {
  
  #dat = analysis_ds
  #xvar = "TEMPERATURE"
  #yvar = "Age"
  #cov = "year"
  # clustervar = xvar
  #c = 101.0
  varlist <- unique(c(yvar, "TEMPERATURE", cov))
  
  covs <- paste0(cov, collapse = "+")
  rs <- paste("TEMPERATURE", covs, sep = "|")
  fmla <- as.formula(paste(yvar, rs, sep = "~"))
  
  dat_sub <- dat %>% select(all_of(varlist)) %>% na.omit()
  
  #dat_sub$TEMPERATURE <- as.numeric(dat_sub$TEMPERATURE)
  dat_sub[[yvar]] <- as.numeric(dat_sub[[yvar]])
  
  # Preliminary RDHonest run
  pre <- RDHonest(
    fmla,
    data = dat_sub,
    cutoff = c,
    kern = "triangular",
    M = 1.0,
    se.method = "EHW"
  )
  
  Mb <- RDSmoothnessBound(pre, s=2) %>% pull(estimate)
  
  # Final sharp RD with new M
  M_final <- max(Mb, 1)
  
  fit <- RDHonest(
    fmla,
    data = dat_sub,
    cutoff = c,
    kern = "triangular",
    opt.criterion = "FLCI",
    M = M_final,
    se.method = "EHW",
    sclass = "H"
    #point.inference = T,
    #clusterid = dat_sub %>% pull(clustervar)
  )
  
  df <- data.frame(TEMPERATURE = fit$data$X, yvar = fit$data$Y)
  
  df$yhat <- fit$lm$fitted.values
  
  yhat_0 = df %>% filter(TEMPERATURE == 0) %>% pull(yhat)
  
  yhat_0 = yhat_0 - fit[["lm"]][["coefficients"]][["I(TEMPERATURE>0)"]]
  
  newdata <- data.frame(TEMPERATURE = -0.001, 
                        yvar = yhat_0, 
                        yhat = yhat_0)
  
  colnames(newdata)[1:2] <- c("TEMPERATURE", yvar)
  df <- rbind.data.frame(df, newdata)
  
  # Aggregate: one point per unique running variable value
  df_avg <- df %>%
    dplyr::group_by(TEMPERATURE) %>%
    dplyr::summarise(
      mean_y = mean(!!sym(yvar), na.rm = TRUE),
      mean_fit = mean(yhat, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Split fitted values into left and right of cutoff for two-line plotting
  df_avg_left <- df_avg %>% filter(TEMPERATURE < 0)
  df_avg_right <- df_avg %>% filter(TEMPERATURE >= 0)
  
  #clow = 0
  #chigh = 1
  
  plt <- ggplot(df_avg, aes_string(x = "TEMPERATURE", y = "mean_y")) +
    geom_vline(xintercept = 0-fit[["coefficients"]][["bandwidth"]], color = "grey80", linetype = "dashed") + 
    geom_vline(xintercept = fit[["coefficients"]][["bandwidth"]], color = "grey80", linetype = "dashed") +
    geom_point(aes(y = mean_fit), color = "skyblue", size = 2) +
    geom_line(data = df_avg_left %>% 
                filter(TEMPERATURE >= 0-fit[["coefficients"]][["bandwidth"]]), aes(y = mean_fit),  linewidth = 0.5, color = "red") +
    geom_line(data = df_avg_right %>% filter(
      TEMPERATURE <= fit[["coefficients"]][["bandwidth"]]), aes(y = mean_fit),  linewidth = 0.5, color = "red") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    labs(
      title = paste0("RDHonest Sharp RD Fit (", yvar, " by first body temperature reading)"),
      subtitle = paste0(
        "Estimate = ",
        round(fit$coefficients$estimate[1], 3), " (",
        round(fit$coefficients$conf.low[1], 3), ", ",
        round(fit$coefficients$conf.high[1], 3), "). ",
        "Delta: ", round(as.numeric(fit$coefficients$estimate[1])/as.numeric(df_avg$mean_y), 3) * 100,
        "%. Effective observations: ", comma(fit$coefficients$eff.obs), "\n"
      ),
      x = "TEMPERATURE",
      y = paste("Mean", yvar),
      caption = paste0("Formula: ", yvar, "~ TEMPERATURE |", covs)
    ) +
    ylim(clow, chigh) +
    xlab(paste0("TEMPERATURE (cutoff = ", c, " F)")) +
    theme_minimal()
  
  list(fit, plt)
}

# Units that lie exactly at the cutoff are considered treated, sin ethe definiton of the treatment assignment is that the running bariable lies weakly above the cutoff, xi >= c0.
# You cannot apply the conventional continuity-based approach to settings where the running variable takes on only a few distinct values.
# The conditonal estimation function is almost never linear or quadratic.
# When the CEF is estimated over a sufficiently narrow bandwidth, the specific bias nears 0.

# Kolesar and Rothe (2018) introduced bounded second derivative confidence intervals.


analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 100.4 & TEMPERATURE <=101.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  mutate(source = "Body Temperature") 

analysis_ds <- analysis_ds %>% collect() %>%
  mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
         female = if_else(gender == "F", 1, 0)) %>% head(10000)

# Set covariates
covariates1 = c("site", "hour", "weekday", "month", "year")
covariates2 = c("Age", "comorb_sum", "raceeth", "gender", "site", "hour", "weekday", "month", "year")

# Placebo - Tests:
rd_age <- plot_rdhonest_avg(dat = analysis_ds, c = 101,
                            clow = 0, chigh = 85, yvar = "Age")
rd_comorb_sum <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                                   cov = covariates1,
                                   clow = 0, chigh = 8, yvar = "comorb_sum")
rd_days_inpatient <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                                       cov = covariates1, 
                                       clow = 0, chigh = 30, yvar = "days_inpatient")
rd_female <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                               cov = covariates1, 
                               clow = 0, chigh = 1, yvar = "female")

rd_non_white <- plot_rdhonest_avg(dat = analysis_ds, 
                                  c = 101, 
                                  cov = covariates1, 
                                  clow = 0, chigh = 1, yvar = "non_white")

# Outcomes - Raw
rd_count_L <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                                cov = covariates1, 
                                clow = 0, chigh = 10, yvar = "count_L")
rd_count_R <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                                #cov = covariates1, 
                                clow = 0, chigh = 3, yvar = "count_R")
rd_count_M <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                                #cov = covariates1, 
                                clow = 0, chigh = 8, yvar = "count_M")
rd_admit <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                              cov = covariates1,
                              clow = 0, chigh = 1, yvar = "admit")
rd_d24 <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                            #cov = covariates1, 
                            clow = 0, chigh = 0.5, yvar = "discharge_24")
rd_d36 <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                            #cov = covariates1, 
                            clow = 0, chigh = 0.5, yvar = "discharge_36")
rd_d48 <- plot_rdhonest_avg(dat = analysis_ds, c = 101, 
                            #cov = covariates1, 
                            clow = 0, chigh = 0.5, yvar = "discharge_48")
rd_dead30 <- plot_rdhonest_avg(dat = analysis_ds, c = 101,
                               #cov = covariates1,
                               clow = 0, chigh = 0.1, yvar = "dead30")

# Outcomes - Covariate Adjusted
rd_count_L_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 10, yvar = "count_L")
rd_count_R_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 3, yvar = "count_R")
rd_count_M_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 8, yvar = "count_M")
rd_admit_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 1, yvar = "admit")

# R Crashed when I attempted these...
rd_d24_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 0.5, yvar = "discharge_24")
rd_d36_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 0.5, yvar = "discharge_36")
rd_d48_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 0.5, yvar = "discharge_48")
rd_dead30_c <- plot_rdhonest_avg(dat = analysis_ds, c = 101, cov = covariates2, clow = 0, chigh = 0.1, yvar = "dead30")

# 100.4 F
plot_rdhonest_avg(dat = analysis_ds, c = 100.4, clow = 0, chigh = 3, yvar = "count_R")

analysis_ds_h <- analysis_ds %>% head(20000)

y <- analysis_ds_h$count_L
x <- analysis_ds_h$TEMPERATURE
cutoff = 101
## RDRobust
# Local linear
fit_lin <- rdrobust(
  y, 
  x, 
  c=101,
  kernel = "triangular",
  p = 1,
  q = 2,
  masspoints = "adjust",
  vce = "nn",
  nnmatch = 3
)

# Quadratic
fit_quad <- rdrobust(
  y, 
  x, 
  c=101,
  kernel = "triangular",
  p = 1,
  q = 3, # Quadratic
  masspoints = "adjust",
  vce = "nn",
  nnmatch = 3
)

# Cubic
fit_cub <- rdrobust(
  y, 
  x, 
  c=101,
  p = 1,
  kernel = "triangular",
  q = 4, # Cubic
  masspoints = "adjust",
  vce = "nn",
  nnmatch = 3
)

grid <- data.frame(x = seq(min(x)), max(x), length.out = 300)

ylin_plt <- rdplot(y, x, c = cutoff, 
                   kernel = "triangular",
                   p = 1, # Quadratic
                   masspoints = "adjust",
                   #vce = "nn",
                   #nnmatch = 3
                   )

yquad_plt <- rdplot(y, x, c = cutoff, 
                   kernel = "triangular",
                   p = 2, # Quadratic
                   masspoints = "adjust",
                   #vce = "nn",
                   #nnmatch = 3
)

ycubic_plt <- rdplot(y, x, c = cutoff, 
                    kernel = "triangular",
                    p = 3, # Quadratic
                    masspoints = "adjust",
                    #vce = "nn",
                    #nnmatch = 3
)


rdplot(analysis_ds$admit, 
       analysis_ds$TEMPERATURE,  c = 101.0, p =1)

fit <- rdrobust(analysis_ds$admit, 
         analysis_ds$TEMPERATURE,  c = 101.0, p =1)



