# VS-1.2.0 ABX and CDIFF modeling:

## Nick Cardamone
## Date: 9/19/2025
## Last updated: 9/19/2025

library(parquetize)
library(dplyr)
library(arrow)
library(RDHonest)
library(rddensity)
library(rdrobust)
library(ggplot2)
library(scales)
library(tidyverse) # helper functions
library(table1)
library(data.table)
###  Read in parquet files and join ###

# Cohort:
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 100.4 & TEMPERATURE <=101.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
         female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Antibiotics:
med_edis_orders_cprs_abx <- open_dataset("parquet/med_edis_orders_cprs_abx.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID)) %>%
  group_by(EDISLogSID) %>%
  dplyr::summarize(
            count_any_ABX = sum(is_any_M),
            count_top3_ABX = sum(is_top3_M),
            count_bs1_ABX = sum(is_broad_spectrum_1_M),
            count_bs2_ABX = sum(is_broad_spectrum_2_M)) %>%
  collect()


# CDiff Diagnoses:
cdiff_dx_analysis <- open_dataset("parquet/cdiff_dx_analysis.parquet") %>%
  collect()

# CDiff Lab Orders:
analysis_ds_cdiff <- open_dataset("parquet/analysis_ds_cdiff.parquet") %>%
  select(EDISLogSID, count_diff90, count_diff180, count_diff365, lab_diff90, lab_diff180, lab_diff365) %>%
  collect()

# Join:
analysis_ds <- analysis_ds %>%
  left_join(med_edis_orders_cprs_abx, by = "EDISLogSID") %>%
  left_join(cdiff_dx_analysis, by = "EDISLogSID") %>%
  left_join(analysis_ds_cdiff, by = "EDISLogSID") 

setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  count_any_ABX = replace_na(count_any_ABX, 0),
  count_top3_ABX = replace_na(count_top3_ABX, 0),
  count_bs1_ABX = replace_na(count_bs1_ABX, 0),
  count_bs2_ABX = replace_na(count_bs2_ABX, 0)
 # days_inpatient = replace_na(days_inpatient, 0)
  
)]

analysis_ds %>% write_parquet("parquet/analysis_ds-9-26-2025.parquet")

# Set covariates
covariates1 = c("site", "hour", "weekday", "month", "year")
covariates2 = c("Age", "comorb_sum", "raceeth", "gender", "site", "hour", "weekday", "month", "year")
cutoff=101

# Antibiotics:

table1(~ Age+ 
         comorb_sum + 
         non_white + 
         days_inpatient +
         female
         , data = analysis_ds)

analysis_ds_abx <- analysis_ds %>% 
  transmute(TEMPERATURE, 
         count_any_ABX, 
         count_top3_ABX, 
         count_bs1_ABX, 
         count_bs2_ABX,
         dx_diffprior,
         dx_diff4,
         dx_ineligible = if_else(dx_diffprior == 1 | dx_diff4 == 1, "Ineligible", "Eligible"),
         dx_diff90,
         dx_diff180,
         dx_diff365,
         lab_diff90,
         lab_diff180,
         lab_diff365,
         Age,
         comorb_sum, 
         non_white, 
         days_inpatient,
         female,
         site,
         hour, 
         weekday, 
         month, 
         year
  ) %>%
  na.omit()

# Table ABX:
table1(~ count_any_ABX+ 
       count_top3_ABX+
       count_bs1_ABX+
       count_bs2_ABX| as.factor(TEMPERATURE), overall = F, 
         data = analysis_ds_abx %>% filter(TEMPERATURE %in% c(100.8, 100.9, 101.0, 101.1, 101.2)))

TEMPERATURE = analysis_ds_abx$TEMPERATURE
# Abx outcomes
count_any_ABX  = analysis_ds_abx$count_any_ABX 
count_top3_ABX  = analysis_ds_abx$count_top3_ABX
count_bs1_ABX = analysis_ds_abx$count_bs1_ABX 
count_bs2_ABX = analysis_ds_abx$count_bs2_ABX
# C.Diff outcomes:
lab_diff90  = analysis_ds_abx$lab_diff90 
lab_diff180  = analysis_ds_abx$lab_diff180
lab_diff365 = analysis_ds_abx$lab_diff365 
# Covariates
site1 = analysis_ds_abx$site
hour1 = analysis_ds_abx$hour 
weekday1 = analysis_ds_abx$weekday 
month1 = analysis_ds_abx$month 
year1 = analysis_ds_abx$year 
Age1 = analysis_ds_abx$Age
comorb_sum1 = analysis_ds_abx$comorb_sum
non_white1 = analysis_ds_abx$non_white
days_inpatient1 = analysis_ds_abx$days_inpatient
female1 = analysis_ds_abx$female
cov_full = cbind(site1, hour1, weekday1, month1, year1, Age1, comorb_sum1, non_white1, days_inpatient1, female1)

# Placebo tests:
# Age at admission:
rdplot_age <- rdplot(Age1, 
                        TEMPERATURE, 
                        c = cutoff, 
                        kernel = "triangular",
                        p = 1, # Quadratic
                        masspoints = "adjust",
                        title = "RD Plot - Age at Admission",
                        y.lim = c(0,85),
                        x.lab = "First body temperature reading in Farenheit", 
                        y.lab = "Age at admission")

# Female:
rdplot_female <- rdplot(female1, 
                     TEMPERATURE, 
                     c = cutoff, 
                     kernel = "triangular",
                     p = 1, # Quadratic
                     masspoints = "adjust",
                     title = "RD Plot - Proportion Female",
                     y.lim = c(0,1),
                     x.lab = "First body temperature reading in Farenheit", 
                     y.lab = "Proportion female")

# Non-white:
rdplot_female <- rdplot(non_white1, 
                        TEMPERATURE, 
                        c = cutoff, 
                        kernel = "triangular",
                        p = 1, # Quadratic
                        masspoints = "adjust",
                        title = "RD Plot - Proportion Non-white",
                        y.lim = c(0,1),
                        x.lab = "First body temperature reading in Farenheit", 
                        y.lab = "Proportion Non-white")


# Comorbidity count:
rdplot_comorb_sum1 <- rdplot(comorb_sum1, 
                        TEMPERATURE, 
                        c = cutoff, 
                        kernel = "triangular",
                        p = 1, # Quadratic
                        masspoints = "adjust",
                        title = "RD Plot - Comorbidity count",
                        y.lim = c(0,10),
                        x.lab = "First body temperature reading in Farenheit", 
                        y.lab = "Comorbidity count")

# Prior year inpatient days 
rdplot_days_inpatient1 <- rdplot(days_inpatient1, 
                             TEMPERATURE, 
                             c = cutoff, 
                             kernel = "triangular",
                             p = 1, # Quadratic
                             masspoints = "adjust",
                             title = "RD Plot - Prior year inpatient days",
                             y.lim = c(0,15),
                             x.lab = "First body temperature reading in Farenheit", 
                             y.lab = "Prior year inpatient days count")

y_sub <- keep$days_inpatient
cov_sub = cbind(c1, c2, c3, c4, c5, c6, c7, c8, c10)

fit_days_inpatient <- rdrobust(y = y_sub, 
                     x = x_sub, 
                     c = cutoff,
                     h = c(hL, hR),
                     p = 1,
                     covs = cov_sub,
                     kernel = "triangular",
                     masspoints = "adjust",
                     bwcheck = "off",
                     vce = "hc1",
                     all = FALSE)
mean(y_sub)

summary(fit_days_inpatient)

# Any antibiotic:
rdplot_anyABX <- rdplot(count_any_ABX, TEMPERATURE, 
       c = cutoff, 
       kernel = "triangular",
       p = 1, # Quadratic
       masspoints = "adjust",
       title = "RD Plot of any abx order",
       y.lim = c(0,1),
       x.lab = "First body temperature reading in Farenheit", 
       y.lab = "Count of abx orders in the first 8 hours after admission")

bw <- rdbwselect(count_any_ABX, 
                 TEMPERATURE, 
                 c=101, 
                 kernel = "triangular", 
                 p=1)$bws

hL <- bw[1]; hR <- bw[2]

keep <- analysis_ds_abx %>% filter((TEMPERATURE >= cutoff - hL) & (TEMPERATURE <= cutoff + hR)) %>% na.omit()
y_sub <- keep$count_any_ABX
x_sub <- keep$TEMPERATURE
c1 = keep$site
c2 = keep$hour 
c3 = keep$weekday 
c4 = keep$month 
c5 = keep$year 
c6 = keep$Age 
c7 = keep$comorb_sum 
c8 = keep$non_white 
c9 = keep$days_inpatient 
c10 = keep$female 

cov_sub = cbind(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10)

fit_anyABX <- rdrobust(y = y_sub, 
                x = x_sub, 
                covs = cov_sub,
                c = cutoff,
                h = c(hL, hR),
                p = 1,
                kernel = "triangular",
                masspoints = "adjust",
                bwcheck = "off",
                vce = "hc1",
                all = FALSE)

mean(y_sub)
summary(fit_anyABX)


rd_count_L_abx <- plot_rdhonest_avg(dat = analysis_ds_abx, 
                                    c = 101, 
                                cov = covariates1, 
                                clow = 0, chigh = 1, yvar = "count_any_ABX")

# Top three antibiotics, Cefepime, Vancomycin, Piperacillin/tazobactam:

rdplot_top3 <- rdplot(count_top3_ABX, 
                      TEMPERATURE, 
                      c = cutoff, 
                      kernel = "triangular",
                      p = 1, # Quadratic,
                      y.lim = c(0,1),
                      masspoints = "adjust",
                      title = "Cefepime, Vancomycin, Piperacillin/tazobactam",
                      x.lab = "First body temperature reading in Farenheit", 
                      y.lab = "Count of abx orders in the first 8 hours after admission")

hL <- bw[1]; hR <- bw[2]

#keep <- analysis_ds_abx %>% filter((TEMPERATURE >= cutoff - hL) & (TEMPERATURE <= cutoff + hR)) %>% na.omit()
y_sub <- keep$count_top3_ABX

fit_top3 <- rdrobust(y = y_sub, 
                x = x_sub, 
                covs = cov_sub,
                c = cutoff,
                h = c(hL, hR),
                p = 1,
                kernel = "triangular",
                masspoints = "adjust",
                bwcheck = "off",
                vce = "hc1",
                all = FALSE)
mean(y_sub)

summary(fit_top3)

# Broad Spectrum 1:

rdplot_bs1 <- rdplot(count_bs1_ABX, 
                      TEMPERATURE, 
                      c = cutoff, 
                      kernel = "triangular",
                      p = 1, # Quadratic,
                      masspoints = "adjust",
                     y.lim = c(0,1),
                      title = "Broad Spectrum V1",
                      x.lab = "First body temperature reading in Farenheit", 
                      y.lab = "Count of abx orders in the first 8 hours after admission")

#keep <- analysis_ds_abx %>% filter((TEMPERATURE >= cutoff - hL) & (TEMPERATURE <= cutoff + hR))
y_sub <- keep$count_bs1_ABX

fit_bs1 <- rdrobust(y = y_sub, 
                     x = x_sub, 
                     covs = cov_sub,
                     c = cutoff,
                     h = c(hL, hR),
                     p = 1,
                     kernel = "triangular",
                     masspoints = "adjust",
                     bwcheck = "off",
                     vce = "hc1",
                     all = FALSE)
mean(y_sub)
summary(fit_bs1)

# Broad Spectrum 2:

rdplot_bs2 <- rdplot(count_bs2_ABX, 
                     TEMPERATURE, 
                     c = cutoff, 
                     kernel = "triangular",
                     p = 1, # Quadratic,
                     masspoints = "adjust",
                     y.lim = c(0,1),
                     title = "Broad Spectrum V2",
                     x.lab = "First body temperature reading in Farenheit", 
                     y.lab = "Count of abx orders in the first 8 hours after admission")

y_sub <- keep$count_bs2_ABX

fit_bs2 <- rdrobust(y = y_sub, 
                    x = x_sub, 
                    covs = cov_sub,
                    c = cutoff,
                    h = c(hL, hR),
                    p = 1,
                    kernel = "triangular",
                    masspoints = "adjust",
                    bwcheck = "off",
                    vce = "hc1",
                    all = FALSE)

mean(y_sub)
summary(fit_bs2)

# CDIFF Outcomes

# C.Diff Labs:
# 90 days - Full Sample
rdplot_lds90_full <- rdplot(lab_diff90, 
                     TEMPERATURE, 
                     c = cutoff, 
                     kernel = "triangular",
                     p = 1, # Quadratic,
                    # y.lim = c(0,1),
                     masspoints = "adjust",
                     title = "RD C.Diff lab 90 days - Entire Sample",
                     x.lab = "First body temperature reading in Farenheit", 
                     y.lab = "C.Diff lab order within 90 days of admission")

y_sub <- keep$lab_diff90

fit_lds90_full <- rdrobust(y = y_sub, 
                    x = x_sub, 
                    covs = cov_sub,
                    c = cutoff,
                    h = c(hL, hR),
                    p = 1,
                    kernel = "triangular",
                    masspoints = "adjust",
                    bwcheck = "off",
                    vce = "hc1",
                    all = FALSE)
mean(y_sub)

summary(fit_lds90_full)

# 180 day C.diff lab - Full Sample
rdplot_lds180_full <- rdplot(lab_diff180, 
                            TEMPERATURE, 
                            c = cutoff, 
                            kernel = "triangular",
                            p = 1, # Quadratic,
                            masspoints = "adjust",
                            #y.lim = c(0,1),
                            
                            title = "C.Diff lab 180 days - Entire Sample",
                            x.lab = "First body temperature reading in Farenheit", 
                            y.lab = "C.Diff lab order within 180 days of admission")

y_sub <- keep$lab_diff180

fit_lds180_full <- rdrobust(y = y_sub, 
                           x = x_sub, 
                           covs = cov_sub,
                           c = cutoff,
                           h = c(hL, hR),
                           p = 1,
                           kernel = "triangular",
                           masspoints = "adjust",
                           bwcheck = "off",
                           vce = "hc1",
                           all = FALSE)
mean(y_sub)
summary(fit_lds180_full)


# 365 day C.diff lab - Full Sample
rdplot_lds365_full <- rdplot(lab_diff365, 
                             TEMPERATURE, 
                             c = cutoff, 
                             kernel = "triangular",
                             p = 1, # Quadratic,
                             masspoints = "adjust",
                            # y.lim = c(0, 1),
                             title = "C.Diff lab 365 days - Entire Sample",
                             x.lab = "First body temperature reading in Farenheit", 
                             y.lab = "C.Diff lab order within 365 days of admission")

y_sub <- keep$lab_diff365

fit_lds365_full <- rdrobust(y = y_sub, 
                            x = x_sub, 
                            covs = cov_sub,
                            c = cutoff,
                            h = c(hL, hR),
                            p = 1,
                            kernel = "triangular",
                            masspoints = "adjust",
                            bwcheck = "off",
                            vce = "hc1",
                            all = FALSE)
mean(y_sub)
summary(fit_lds365_full)

# Limit sample to those with no prior C.Diff diagnosis and none within 96 hours of admission.

limited_sample <- analysis_ds_abx %>% 
  filter(
           dx_diffprior == 0 &
           dx_diff4 == 0
         )

keep <- analysis_ds_abx %>% filter((TEMPERATURE >= cutoff - hL) & (TEMPERATURE <= cutoff + hR)) %>% na.omit()
y_sub <- keep$count_any_ABX
x_sub <- keep$TEMPERATURE
c1 = keep$site
c2 = keep$hour 
c3 = keep$weekday 
c4 = keep$month 
c5 = keep$year 
c6 = keep$Age 
c7 = keep$comorb_sum 
c8 = keep$non_white 
c9 = keep$days_inpatient 
c10 = keep$female 

cov_sub = cbind(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10)

# 90 days - Limited Sample
rdplot_lds90_lim <- rdplot(lab_diff90, 
                            TEMPERATURE, 
                            c = cutoff, 
                            kernel = "triangular",
                            p = 1, # Quadratic,
                            masspoints = "adjust",
                            title = "C.Diff lab 90 days - Limited Sample",
                            x.lab = "First body temperature reading in Farenheit", 
                            y.lab = "C.Diff lab order within 90 days of admission")

keep_limited <- limited_sample %>% filter((TEMPERATURE >= cutoff - hL) & (TEMPERATURE <= cutoff + hR))

y_sub <- keep_limited$lab_diff90
x_sub <- keep_limited$TEMPERATURE
c1 = keep_limited$site
c2 = keep_limited$hour 
c3 = keep_limited$weekday 
c4 = keep_limited$month 
c5 = keep_limited$year 
cov_sub = cbind(c1, c2, c3, c4, c5)

fit_lds90_lim <- rdrobust(y = y_sub, 
                           x = x_sub, 
                           covs = cov_sub,
                           c = cutoff,
                           h = c(hL, hR),
                           p = 1,
                           kernel = "triangular",
                           masspoints = "adjust",
                           bwcheck = "off",
                           vce = "hc1",
                           all = FALSE)

summary(fit_lds90_lim)

# 180 day C.diff lab - Limited Sample

rdplot_lds180_full <- rdplot(lab_diff180, 
                             TEMPERATURE, 
                             c = cutoff, 
                             kernel = "triangular",
                             p = 1, # Quadratic,
                             masspoints = "adjust",
                             title = "C.Diff lab 180 days",
                             x.lab = "First body temperature reading in Farenheit", 
                             y.lab = "C.Diff lab order within 180 days of admission")

fit_lds180_lim <- rdrobust(y = y_sub, 
                            x = x_sub, 
                            covs = cov_sub,
                            c = cutoff,
                            h = c(hL, hR),
                            p = 1,
                            kernel = "triangular",
                            masspoints = "adjust",
                            bwcheck = "off",
                            vce = "hc1",
                            all = FALSE)

summary(fit_lds180_Lim)


# 365 day C.diff lab - Full Sample
rdplot_lds365_full <- rdplot(lab_diff365, 
                             TEMPERATURE, 
                             c = cutoff, 
                             kernel = "triangular",
                             p = 1, # Quadratic,
                             masspoints = "adjust",
                             title = "C.Diff lab 365 days",
                             x.lab = "First body temperature reading in Farenheit", 
                             y.lab = "C.Diff lab order within 365 days of admission")

y_sub <- keep_limited$lab_diff365

fit_lds365_full <- rdrobust(y = y_sub, 
                            x = x_sub, 
                            covs = cov_sub,
                            c = cutoff,
                            h = c(hL, hR),
                            p = 1,
                            kernel = "triangular",
                            masspoints = "adjust",
                            bwcheck = "off",
                            vce = "hc1",
                            all = FALSE)

summary(fit_lds365_full)








