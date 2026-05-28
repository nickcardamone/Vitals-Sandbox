# Combined script: compare rdrobust vs RDHonest for multiple outcomes
# Produces a table with: bandwidth chosen by program, number of observations in bandwidth,
# estimate (95% CI), percent change (relative to mean outcome inside bandwidth)
# Covariate sets: (site, hour, weekday, month, year) and (site, hour, weekday, month, year, Age, comorb_sum, non_white, female)

#install.packages(c("dplyr","rdrobust","RDHonest","sandwich","lmtest","arrow"))


#install.packages(c("dplyr","rdrobust","RDHonest","sandwich","lmtest","arrow"))

suppressPackageStartupMessages({
  library(dplyr)
  library(rdrobust)
  library(RDHonest)
  library(sandwich)
  library(lmtest)
  library(arrow)
  library(data.table)
  library(tidyverse)
})

# Helper: triangular kernel weights
tri_weights <- function(x, cutoff, bw) {
  u <- abs((x - cutoff) / bw)
  w <- ifelse(u <= 1, 1 - u, 0)
  return(w)
}

# Indicate running variable is discrete (mass points). RDHonest can be run with discrete running
# variables; we keep RDHonest enabled. This flag is used to tell rdrobust to adjust for masspoints.
discrete_running <- TRUE

# Output file for incremental saves (safe write after each model)
partial_outfile <- "rd_comparison_results_partial.csv"

# Helper: save a single-row result to CSV immediately (creates file with header if needed)
save_result_row <- function(row_df, file = partial_outfile) {
  row_df <- as.data.frame(row_df)
  write_header <- !file.exists(file)
  tryCatch({
    write.table(row_df, file = file, sep = ",", row.names = FALSE, col.names = write_header, append = !write_header, quote = TRUE)
  }, error = function(e) {
    warning(paste0("Failed to write partial result to ", file, ": ", conditionMessage(e)))
  })
}

# Run analysis for one outcome and a chosen method. Method chooses bandwidth source: "rdrobust" or "RDHonest"
analyze_outcome <- function(dat, outcome, cutoff = 101, covs = NULL, covs_label = "site_time", method = c("rdrobust", "RDHonest"), h_override = NULL) {
  method <- match.arg(method)
  warn_vec <- character()
  capture_warning <- function(expr) {
    withCallingHandlers(expr, warning = function(w) { warn_vec <<- c(warn_vec, conditionMessage(w)); invokeRestart("muffleWarning") })
  }
  if (!(outcome %in% names(dat))) {
    warn_vec <- c(warn_vec, paste0("Outcome not found: ", outcome))
    return(tibble(method = method, covs = covs_label, outcome = outcome, bandwidth = NA_real_, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = paste(unique(warn_vec), collapse = " | ")))
  }
  # Select needed columns and remove NA / NaN / Inf in outcome (y) and TEMPERATURE
  df <- dat %>%
    dplyr::select(TEMPERATURE, y = dplyr::all_of(outcome), dplyr::any_of(covs)) %>%
    dplyr::filter(!is.na(TEMPERATURE) & is.finite(TEMPERATURE) & !is.na(y) & is.finite(y))
  if (!nrow(df)) {
    warn_vec <- c(warn_vec, "No non-missing rows after filtering")
    return(tibble(method = method, covs = covs_label, outcome = outcome, bandwidth = NA_real_, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = paste(unique(warn_vec), collapse = " | ")))
  }
  # --- Method-specific bandwidth selection (fully separated & ensure RDHonest always fits) ---
  bw_use <- NA_real_
  fit_rdh <- NULL
  if (method == "rdrobust") {
    if (!is.null(h_override) && is.finite(h_override) && h_override > 0) {
      bw_use <- as.numeric(h_override)
    } else {
      bw_try <- tryCatch(
        rdbwselect(y = df$y, x = df$TEMPERATURE, c = cutoff, kernel = "triangular", p = 1, masspoints = "adjust")$bws,
        error = function(e) { warn_vec <<- c(warn_vec, paste0("rdbwselect failed: ", conditionMessage(e), "; forcing 0.61")); c(0.61,0.61) }
      )
      bw_use <- max(bw_try[1], bw_try[2])
    }
  } else if (method == "RDHonest") {
    cov_formula <- if (is.null(covs) || length(covs) == 0) "" else paste0("|", paste(covs, collapse = "+"))
    fmla <- as.formula(paste0("y ~ TEMPERATURE ", cov_formula))
    vars_needed <- unique(c("y", "TEMPERATURE", if (is.null(covs)) character() else covs))
    df_rdhonest <- df %>% dplyr::select(dplyr::any_of(vars_needed)) %>% dplyr::filter(complete.cases(.))
    if (!nrow(df_rdhonest)) {
      warn_vec <- c(warn_vec, paste0("No complete cases for RDHonest: ", outcome))
      bw_use <- if (!is.null(h_override) && is.finite(h_override) && h_override > 0) as.numeric(h_override) else 0.61
    } else {
      pre <- tryCatch(RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, kern = "triangular", M = 1.0, se.method = "EHW"),
                      error = function(e) { warn_vec <<- c(warn_vec, paste0("RDHonest pre-step failed: ", conditionMessage(e))); NULL })
      Mb <- NA_real_
      if (!is.null(pre)) {
        Mb <- tryCatch({ RDSmoothnessBound(pre, s = 2)$estimate }, error = function(e1) {
          warn_vec <<- c(warn_vec, paste0("RDSmoothnessBound(s=2) failed: ", conditionMessage(e1), "; retry s=1"))
          tryCatch(RDSmoothnessBound(pre, s = 1)$estimate, error = function(e2) { warn_vec <<- c(warn_vec, paste0("RDSmoothnessBound(s=1) failed: ", conditionMessage(e2))); NA_real_ })
        })
      }
      Mval <- ifelse(!is.na(Mb) && is.finite(Mb), max(Mb, 1), 1)
      # If forced bandwidth provided, attempt to fit with that h directly; else let RDHonest choose (opt.criterion)
      if (!is.null(h_override) && is.finite(h_override) && h_override > 0) {
        fit_rdh <- tryCatch(RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, kern = "triangular", M = Mval, se.method = "EHW", h = h_override, opt.criterion = "FLCI", sclass = "H"),
                            error = function(e) { warn_vec <<- c(warn_vec, paste0("RDHonest forced-h fit failed: ", conditionMessage(e))); NULL })
        bw_use <- as.numeric(h_override)
      } else {
        fit_rdh <- tryCatch(RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, kern = "triangular", opt.criterion = "FLCI", M = Mval, se.method = "EHW", sclass = "H"),
                            error = function(e) { warn_vec <<- c(warn_vec, paste0("RDHonest fit failed: ", conditionMessage(e))); NULL })
        if (!is.null(fit_rdh)) {
          bw_candidates <- list(
            tryCatch(fit_rdh$coefficients$bandwidth, error = function(e) NA_real_),
            tryCatch(fit_rdh$bandwidth, error = function(e) NA_real_),
            tryCatch(fit_rdh$coefficients[["bandwidth"]], error = function(e) NA_real_)
          )
          for (b in bw_candidates) { if (!is.na(b) && is.finite(b) && b > 0) { bw_use <- as.numeric(b); break } }
          if (is.na(bw_use) || !is.finite(bw_use) || bw_use <= 0) {
            warn_vec <- c(warn_vec, "Could not extract RDHonest bandwidth; forcing 0.61")
            bw_use <- 0.61
          }
        } else {
          bw_use <- 0.61
        }
      }
    }
  }
  if (!is.finite(bw_use) || bw_use <= 0) {
    warn_vec <- c(warn_vec, "Non-positive/invalid bandwidth; forcing 0.61")
    bw_use <- 0.61
  }
  # Subset to +/- bw_use for summary stats
  in_bw <- df %>% dplyr::filter(TEMPERATURE >= cutoff - bw_use & TEMPERATURE <= cutoff + bw_use)
  n_in_bw <- nrow(in_bw)
  mean_in_bw <- if (n_in_bw > 0) mean(in_bw$y, na.rm = TRUE) else NA_real_
  estimate <- se <- ci_low <- ci_high <- NA_real_
  if (method == "rdrobust") {
    rd_fit <- capture_warning(tryCatch(rdrobust::rdrobust(y = df$y, x = df$TEMPERATURE, c = cutoff, h = c(bw_use, bw_use), p = 1, kernel = "triangular", masspoints = "adjust", vce = "hc1"), error = function(e) { warn_vec <<- c(warn_vec, paste0("rdrobust failed: ", conditionMessage(e))); NULL }))
    if (!is.null(rd_fit)) {
      idx <- 1L
      if (!is.null(rd_fit$coef) && length(rd_fit$coef) >= idx) estimate <- as.numeric(rd_fit$coef[idx])
      if (!is.null(rd_fit$se) && length(rd_fit$se) >= idx) se <- as.numeric(rd_fit$se[idx])
      if (!is.null(rd_fit$ci) && nrow(rd_fit$ci) >= idx) { ci_low <- as.numeric(rd_fit$ci[idx,1]); ci_high <- as.numeric(rd_fit$ci[idx,2]) }
      if ((is.na(ci_low) || is.na(ci_high)) && !is.na(estimate) && !is.na(se)) { ci_low <- estimate - 1.96*se; ci_high <- estimate + 1.96*se }
    }
  } else { # RDHonest estimation using final fit (already computed in pipeline)
    if (!is.null(fit_rdh)) {
      est_try <- tryCatch(fit_rdh$coefficients$estimate[1], error = function(e) NA_real_)
      ci_l <- tryCatch(fit_rdh$coefficients$conf.low[1], error = function(e) NA_real_)
      ci_h <- tryCatch(fit_rdh$coefficients$conf.high[1], error = function(e) NA_real_)
      if (!is.na(est_try)) estimate <- as.numeric(est_try)
      if (!is.na(ci_l) && !is.na(ci_h)) { ci_low <- as.numeric(ci_l); ci_high <- as.numeric(ci_h); se <- (ci_high - ci_low)/(2*1.96) }
    } else {
      warn_vec <- c(warn_vec, "RDHonest fit object unavailable; estimates NA")
    }
  }
  pct_change <- ifelse(is.na(mean_in_bw) || mean_in_bw == 0 || is.na(estimate), NA_real_, round(100 * estimate / mean_in_bw, 3))
  tibble(
    method = method,
    covs = covs_label,
    outcome = outcome,
    bandwidth = bw_use,
    n = as.integer(n_in_bw),
    eff_obs = as.integer(n_in_bw),
    estimate = estimate,
    se = se,
    ci_low = ci_low,
    ci_high = ci_high,
    pct_change = pct_change,
    mean_in_bw = mean_in_bw,
    warnings = if (length(warn_vec)) paste(unique(warn_vec), collapse = " | ") else NA_character_
  )
}

# Scenario-based 8-run wrapper (replaces old compare_all logic) per user spec
compare_all <- function(dat, outcomes, cutoff = 101) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  # Scenario definitions (RDRobust a1-d1, RDHonest a2-d2)
  scen_defs <- tibble::tribble(
    ~scenario, ~method,    ~lower,  ~upper,  ~force_bw,
#    "a1",      "rdrobust", 100.4, 101.9,   NA_real_,
#    "b1",      "rdrobust", 100.0, 101.9,   NA_real_,
#    "c1",      "rdrobust",  99.0, 102.9,   NA_real_,
    "d1",      "rdrobust",  99.0, 102.9,   0.61,
#    "a2",      "RDHonest", 100.4, 101.9,   NA_real_,
#    "b2",      "RDHonest", 100.0, 101.9,   NA_real_,
#    "c2",      "RDHonest",  99.0, 102.9,   NA_real_,
#    "d2",      "RDHonest",  99.0, 102.9,   0.61
  )
  total_models <- length(outcomes) * nrow(scen_defs)
  step <- 0
  pb <- txtProgressBar(min = 0, max = total_models, style = 3)
  rows <- vector("list", total_models)
  for (out in outcomes) {
    for (i in seq_len(nrow(scen_defs))) {
      sc <- scen_defs[i,]
      step <- step + 1
      msg_header <- sprintf("[%d/%d] outcome=%s scenario=%s method=%s", step, total_models, out, sc$scenario, sc$method)
      message(msg_header, " — filtering window [", sc$lower, ", ", sc$upper, "]")
      start_time <- Sys.time()
      df_win <- dat %>% dplyr::filter(TEMPERATURE >= sc$lower, TEMPERATURE <= sc$upper)
      if (!nrow(df_win)) {
        end_time <- Sys.time(); elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
        rows[[step]] <- tibble::tibble(method = sc$method, covs = "site_time", outcome = out, bandwidth = NA_real_, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = "empty window", scenario = sc$scenario, window_lower = sc$lower, window_upper = sc$upper, bandwidth_program = NA_real_, bandwidth_source = NA_character_, start_time = as.character(start_time), end_time = as.character(end_time), time_secs = elapsed)
        setTxtProgressBar(pb, step)
        next
      }
      permitted_half <- min(cutoff - sc$lower, sc$upper - cutoff)
      init_run <- analyze_outcome(df_win, out, cutoff = cutoff, covs = covs_reduced, covs_label = "site_time", method = sc$method, h_override = sc$force_bw)
      program_bw <- init_run$bandwidth[1]
      bw_source <- if (!is.na(sc$force_bw)) "forced" else "program"
      final_run <- init_run
      if (is.na(sc$force_bw) && !is.na(program_bw) && program_bw > permitted_half) {
        final_run <- analyze_outcome(df_win, out, cutoff = cutoff, covs = covs_reduced, covs_label = "site_time", method = sc$method, h_override = 0.61)
        bw_source <- "forced_0.61_exceeds_window"
      }
      end_time <- Sys.time(); elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
      final_run$scenario <- sc$scenario
      final_run$window_lower <- sc$lower
      final_run$window_upper <- sc$upper
      final_run$bandwidth_program <- program_bw
      final_run$bandwidth_source <- bw_source
      final_run$start_time <- as.character(start_time)
      final_run$end_time <- as.character(end_time)
      final_run$time_secs <- elapsed
      rows[[step]] <- final_run
      setTxtProgressBar(pb, step)
    }
  }
  close(pb)
  dplyr::bind_rows(rows)
}

# Cohort:
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 99 & TEMPERATURE <=102.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) 

# Antibiotics:
med_edis_orders_cprs_abx <- open_dataset("parquet/med_edis_orders_cprs_abx.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID)) %>%
  group_by(EDISLogSID) %>%
  dplyr::summarize(
    count_any_ABX = sum(is_any_M),
    count_top3_ABX = sum(is_top3_M),
    count_bs1_ABX = sum(is_broad_spectrum_1_M),
    count_bs2_ABX = sum(is_broad_spectrum_2_M)) 

# CDiff Diagnoses:
cdiff_dx_analysis <- open_dataset("parquet/cdiff_dx_analysis.parquet") 

# CDiff Lab Orders:
analysis_ds_cdiff <- open_dataset("parquet/analysis_ds_cdiff.parquet") %>%
  select(EDISLogSID, 
         count_diff90, 
         count_diff180, 
         count_diff365, 
         lab_diff90, 
         lab_diff180, 
         lab_diff365)

# Top medications (see VS-1.3.1 Top Medications Analysis)
topmeds <- arrow::open_dataset("parquet/med_edis_orders_cprs_topmeds_sum.parquet") 
ct_xray_mri <- arrow::open_dataset("parquet/red_edis_orders_cprs_topmeds_sum.parquet")
toplabs <- arrow::open_dataset("parquet/edis_orders_cprs_toplabs_sum.parquet") 

# Join:
analysis_ds <- analysis_ds %>%
  left_join(med_edis_orders_cprs_abx, by = "EDISLogSID") %>%
  left_join(cdiff_dx_analysis, by = "EDISLogSID") %>%
  left_join(analysis_ds_cdiff, by = "EDISLogSID") %>%
  left_join(topmeds, by = "EDISLogSID") %>%
  left_join(ct_xray_mri, by = "EDISLogSID") %>%
  left_join(toplabs, by = "EDISLogSID")

analysis_ds <- analysis_ds %>% collect()

# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  count_any_ABX = coalesce(count_any_ABX, 0),
  count_top3_ABX = coalesce(count_top3_ABX, 0),
  count_bs1_ABX = coalesce(count_bs1_ABX, 0),
  count_bs2_ABX = coalesce(count_bs2_ABX, 0),
  any_abx = if_else(count_any_ABX > 0, 1, 0),
  any_abxtop3 = if_else(count_top3_ABX > 0, 1, 0),
  any_bs1_ABX = if_else(count_bs1_ABX > 0, 1, 0),
  any_bs2_ABX = if_else(count_bs2_ABX > 0, 1, 0),
  comorb_sum = coalesce(comorb_sum, 0),
  days_inpatient = coalesce(days_inpatient, 0),
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0),
  count_R = coalesce(count_R, 0),
  any_R = if_else(count_R > 0, 1, 0),
  any_BLOODCULTURE_CS = if_else(any_BLOODCULTURE + any_CULTURE_SUSCEPT > 0, 1, 0),
  any_CBC_plus_CBDIFF = if_else(any_CBC + any_CBCDIFF > 0, 1, 0)
)]


# Main outcomes:
outcomes_main <- c("count_L", 
                   "count_R", 
                   "count_M", 
                   "admit", 
                   "discharge_24", 
                   "discharge_36", 
                   "discharge_48", 
                   "dead30")

# Secondary outcomes: C.diff

outcomes_cdiff = c("dx_diff90", 
                   "dx_diff180",
                   "dx_diff365",
                   "lab_diff90", 
                   "lab_diff180", 
                   "lab_diff365"
)

# Secondary outcomes: Antibiotics

outcomes_abx = c(
  "any_abx",
  "any_abxtop3",
  "any_bs1_ABX")

# Secondary outcomes: Top medications

outcomes_meds = c(
  "count_sodium_chloride",
  "count_acetaminophen",
  "count_ibuprofen",
  "count_acetaminophen_ibuprofen",
  "count_ondansetron",
  "count_prednisone",
  "count_ketorolac"
)

# Secondary outcomes: Top radiology

outcomes_rads = c(
  "count_MRI",
  "count_CT",
  "count_CT_MRI",
  "count_XRAY",
  "any_MRI",
  "any_CT",
  "any_CT_MRI",
  "any_XRAY"
)

# Secondary outcomes: Top labs

outcomes_bc = c(
  "any_BLOODCULTURE",
  "any_BLOODCULTURE_CS",
  "any_LACTIC",
  "any_URINALYSIS",
  "any_CBCDIFF",
  "any_CBC_plus_CBDIFF"
)

setDT(analysis_ds)
analysis_ds_tst <- analysis_ds[, .SD[sample(.N, min(.N, 100))], by = TEMPERATURE]

results_main <- compare_all(analysis_ds, outcomes_main, cutoff = 101)
write.csv(results_main, file = "batch_10_7_2025/model_MAIN.csv", row.names = FALSE)

results_cdiff <- compare_all(analysis_ds %>% filter(dx_diffprior == 0 & dx_diff4 == 0), outcomes_cdiff, cutoff = 101)
write.csv(results_cdiff, file = "batch_10_7_2025/model_CDIFF_SUBSAMPLE.csv", row.names = FALSE)

results_cdiff_full <- compare_all(analysis_ds, outcomes_cdiff, cutoff = 101)
write.csv(results_cdiff_full, file = "batch_10_7_2025/CDIFF_FULLSAMPLE.csv", row.names = FALSE)

results_abx <- compare_all(analysis_ds, outcomes_abx, cutoff = 101)
write.csv(results_abx, file = "batch_10_7_2025/model_ABX.csv", row.names = FALSE)

results_meds <- compare_all(analysis_ds, outcomes_meds, cutoff = 101)
write.csv(results_meds, file = "batch_10_7_2025/model_MEDS.csv", row.names = FALSE)

results_toplabs <- compare_all(analysis_ds, outcomes_bc, cutoff = 101)
write.csv(results_toplabs, file = "batch_10_7_2025/model_LABS.csv", row.names = FALSE)

results_rads <- compare_all(analysis_ds, outcomes_rads, cutoff = 101)
write.csv(results_rads, file = "batch_10_7_2025/model_RADS.csv", row.names = FALSE)

# Age graph:

dat_age <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>% 
  transmute(EDISLogSID, admit, Age = floor(Age), site, hour, weekday, month, year) %>%
  collect()

dat_age_summary <- dat_age %>% 
  transmute(admit, Age = floor(Age)) %>%
  group_by(Age) %>% 
  summarize(Prop_Admit=mean(admit, na.rm = T), n = n()) 


dat_age_fit <- fixest::feglm(admit ~ Age | site + hour + weekday + month +year, dat_age,
                             family = binomial(link = "logit"))

fe_age = fixest::fixef(dat_age_fit)
#summary(fe_age) 
admit_mean = mean(dat_age$admit)
dat_age_plot =  data.frame(Prop_Admit = fe_age$Age + admit_mean) %>% rownames_to_column(var = "Age")

dat_age_plot %>%
  ggplot(aes(x = Age, y = Prop_Admit)) +
  geom_point() +
  ggplot2::theme_minimal() +
  labs(title = "Proportion admitted by age at ED visit (years)", y = "Proportion admitted")

age_range <- seq(min(dat_age$Age, na.rm = TRUE), 
                 max(dat_age$Age, na.rm = TRUE), 
                 length.out = 100)

# Create prediction data with representative fixed effects
# Use the most common/modal values for fixed effects
pred_data <- data.frame(
  Age = age_range,
  site = names(sort(table(dat_age$site), decreasing = TRUE))[1],  # Most common site
  hour = names(sort(table(dat_age$hour), decreasing = TRUE))[1],  # Most common hour
  weekday = names(sort(table(dat_age$weekday), decreasing = TRUE))[1],  # Most common weekday
  month = names(sort(table(dat_age$month), decreasing = TRUE))[1],  # Most common month
  year = names(sort(table(dat_age$year), decreasing = TRUE))[1]   # Most common year
)

# Generate predictions
pred_data$predicted_prob <- predict(dat_age_fit, newdata = pred_data, type = "response")

# Create the plot
ggplot(pred_data, aes(x = Age, y = predicted_prob)) +
  geom_point(color = "blue", size = 1.2) +
  labs(
    title = "Predicted Probability of Admission by Age",
    subtitle = "Fixed effects logistic regression (holding site, hour, weekday, month, year of admission constant)",
    x = "Age (years)",
    y = "Predicted Probability of Admission"
  ) +
  scale_x_continuous(breaks = c(20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100)) +
  scale_y_continuous(labels = scales::percent_format(), breaks = c(0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45)) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))


# Create 5-year age bins
pred_data <- pred_data %>%
  mutate(age = Age,
    age_bin = case_when(
      age >= 20 & age < 25 ~ "20-24",
      age >= 25 & age < 30 ~ "25-29", 
      age >= 30 & age < 35 ~ "30-34",
      age >= 35 & age < 40 ~ "35-39",
      age >= 40 & age < 45 ~ "40-44",
      age >= 45 & age < 50 ~ "45-49",
      age >= 50 & age < 55 ~ "50-54",
      age >= 55 & age < 60 ~ "55-59",
      age >= 60 & age < 65 ~ "60-64",
      age >= 65 & age < 70 ~ "65-69",
      age >= 70 & age < 75 ~ "70-74",
      age >= 75 & age < 80 ~ "75-79",
      age >= 80 & age < 85 ~ "80-84",
      age >= 85 & age < 90 ~ "85-89",
      age >= 90 & age < 95 ~ "95",
      TRUE ~ "95-100"
    ),
    age_midpoint = case_when(
      age >= 20 & age < 25 ~ 22.5,
      age >= 25 & age < 30 ~ 27.5,
      age >= 30 & age < 35 ~ 32.5,
      age >= 35 & age < 40 ~ 37.5,
      age >= 40 & age < 45 ~ 42.5,
      age >= 45 & age < 50 ~ 47.5,
      age >= 50 & age < 55 ~ 52.5,
      age >= 55 & age < 60 ~ 57.5,
      age >= 60 & age < 65 ~ 62.5,
      age >= 65 & age < 70 ~ 67.5,
      age >= 70 & age < 75 ~ 72.5,
      age >= 75 & age < 80 ~ 77.5,
      age >= 80 & age < 85 ~ 82.5,
      age >= 85 & age < 90 ~ 87.5,
      age >= 90 & age < 95 ~ 92.5,
      TRUE ~ 97.5
    )
  )

# Calculate observed and predicted proportions by age bin
binned_results <- pred_data %>%
  group_by(age_bin, age_midpoint) %>%
  summarise(
    predicted_prop = mean(predicted_prob, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(age_midpoint)

# Create the plot
ggplot(binned_results, aes(x = age_midpoint)) +
  geom_point(aes(y = predicted_prop), color = "blue", size = 3, alpha = 0.8) +
  labs(
    title = "Admission Rates by Age Group (5-Year Bins)",
    x = "Age (years)",
    y = "Proportion Admitted",
    caption = "Model: admit ~ age | site + hour + weekday + month + year"
  ) +
  scale_x_continuous(breaks = seq(20, 90, 10)) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 11),
    plot.caption = element_text(size = 9, hjust = 0)
  )


# Check comorbidity score:


analysis_ds_comorb <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>% 
  filter(is.na(comorb_sum)) %>% collect()

