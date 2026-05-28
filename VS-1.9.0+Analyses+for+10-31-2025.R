
suppressPackageStartupMessages({
  library(dplyr)
  library(rdrobust)
  library(RDHonest)
  library(sandwich)
  library(lmtest)
  library(VINCI)
  library(arrow)
  library(data.table)
  library(tidyverse)
  library(arrow)
})

# Run analysis for one outcome and a chosen method. Method chooses bandwidth source: "rdrobust" or "RDHonest"
analyze_outcome <- function(dat, outcome, cutoff = 101, covs = NULL, covs_label = "site_time", method = "rdrobust", h_override = NULL) {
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
        rdbwselect(y = df$y, x = df$TEMPERATURE, c = cutoff, kernel = "uniform", p = 1, masspoints = "adjust")$bws,
        error = function(e) { warn_vec <<- c(warn_vec, paste0("rdbwselect failed: ", conditionMessage(e), "; forcing 0.61")); c(0.61,0.61) }
      )
      bw_use <- max(bw_try[1], bw_try[2])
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
    rd_fit <- capture_warning(tryCatch(rdrobust::rdrobust(y = df$y, x = df$TEMPERATURE, c = cutoff, h = c(bw_use, bw_use), p = 1, kernel = "uniform", masspoints = "adjust", vce = "hc1"), error = function(e) { warn_vec <<- c(warn_vec, paste0("rdrobust failed: ", conditionMessage(e))); NULL }))
    if (!is.null(rd_fit)) {
      idx <- 1L
      if (!is.null(rd_fit$coef) && length(rd_fit$coef) >= idx) estimate <- as.numeric(rd_fit$coef[idx])
      if (!is.null(rd_fit$se) && length(rd_fit$se) >= idx) se <- as.numeric(rd_fit$se[idx])
      if (!is.null(rd_fit$ci) && nrow(rd_fit$ci) >= idx) { ci_low <- as.numeric(rd_fit$ci[idx,1]); ci_high <- as.numeric(rd_fit$ci[idx,2]) }
      if ((is.na(ci_low) || is.na(ci_high)) && !is.na(estimate) && !is.na(se)) { ci_low <- estimate - 1.96*se; ci_high <- estimate + 1.96*se }
    }
  } else {
      warn_vec <- c(warn_vec, "Estimates NA")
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

# Scenario-based wrapper - TASK: Compare bandwidth intervals for rdrobust
compare_bandwidth_intervals <- function(dat, outcomes, cutoff = 101) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  # Define the four intervals to test
  scen_defs <- tibble::tribble(
    ~scenario, ~method,    ~lower,  ~upper,  ~force_bw,
   # "a",       "rdrobust", 100.0,   101.9,   NA_real_,
   # "b",       "rdrobust",  99.0,   102.9,   NA_real_,
   # "c",       "rdrobust",  98.0,   103.9,   NA_real_,
    "d",       "rdrobust",  97.0,   104.9,   0.56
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
        final_run <- analyze_outcome(df_win, out, cutoff = cutoff, covs = covs_reduced, covs_label = "site_time", method = sc$method, h_override = 0.53)
        bw_source <- "forced_0.53_exceeds_window"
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

# TASK: Subgroup analysis with forced bandwidth 0.56
compare_subgroups <- function(dat, outcomes, cutoff = 101, forced_bw = 0.56) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  
  # Define subgroups
  subgroup_defs <- list(
    list(name = "whole_sample", filter_expr = NULL),
    list(name = "age_65_and_above", filter_expr = quote(Age >= 65)),
    list(name = "age_below_65", filter_expr = quote(Age < 65)),
    list(name = "race_white", filter_expr = quote(raceeth == "WHITE")),
    list(name = "race_nonwhite", filter_expr = quote(raceeth != "WHITE")),
    list(name = "elixhauser_3_and_above", filter_expr = quote(comorb_sum < 3)),
    list(name = "elixhauser_3_and_above", filter_expr = quote(comorb_sum >= 3)),
    list(name = "men", filter_expr = quote(gender == "M")),
    list(name = "women", filter_expr = quote(gender == "F"))
  )
  
  total_models <- length(outcomes) * length(subgroup_defs)
  step <- 0
  pb <- txtProgressBar(min = 0, max = total_models, style = 3)
  rows <- vector("list", total_models)
  
  for (out in outcomes) {
    for (sg in subgroup_defs) {
      step <- step + 1
      msg_header <- sprintf("[%d/%d] outcome=%s subgroup=%s", step, total_models, out, sg$name)
      message(msg_header)
      start_time <- Sys.time()
      
      # Apply subgroup filter
      if (is.null(sg$filter_expr)) {
        df_sub <- dat
      } else {
        df_sub <- dat %>% dplyr::filter(!!sg$filter_expr)
      }
      
      if (!nrow(df_sub)) {
        end_time <- Sys.time(); elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
        rows[[step]] <- tibble::tibble(method = "rdrobust", covs = "site_time", outcome = out, bandwidth = forced_bw, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = "empty subgroup", subgroup = sg$name, start_time = as.character(start_time), end_time = as.character(end_time), time_secs = elapsed)
        setTxtProgressBar(pb, step)
        next
      }
      
      result <- analyze_outcome(df_sub, out, cutoff = cutoff, covs = covs_reduced, covs_label = "site_time", method = "rdrobust", h_override = forced_bw)
      
      end_time <- Sys.time(); elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
      result$subgroup <- sg$name
      result$start_time <- as.character(start_time)
      result$end_time <- as.character(end_time)
      result$time_secs <- elapsed
      rows[[step]] <- result
      setTxtProgressBar(pb, step)
    }
  }
  close(pb)
  dplyr::bind_rows(rows)
}

# ============================================================================
# TASK 1: Health placebo testing
# ============================================================================

# Connect to databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Cohort:
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 97 & TEMPERATURE <=104.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  days_inpatient = coalesce(days_inpatient, 0)
)]

# Task 1: Health placebos

outcomes_placebo <- c("days_inpatient", "PULSE", "SYSBP", "O2")

# Placebo outcomes

covs_reduced <- c("site", "hour", "weekday", "month", "year")
task1_results <- vector("list", length(outcomes_placebo))

for (i in seq_along(outcomes_placebo)) {
  out <- outcomes_placebo[i]
  message(sprintf("Running analysis for %s...", out))
  task1_results[[i]] <- analyze_outcome(analysis_ds, 
                                        out, 
                                        cutoff = 101, 
                                        covs = covs_reduced, 
                                        covs_label = "site_time",
                                        method = "rdrobust", 
                                        h_override = 0.56)
}

task1_placebo <- bind_rows(task1_results)
write.csv(task1_placebo, file = "batch_10-31-2025/TASK1_Placebo.csv", row.names = FALSE)


# ============================================================================
# TASK 2: Health placebo testing
# ============================================================================

# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0),
  comorb_sum = coalesce(comorb_sum, 0)
  
)]

outcomes_main <- c("count_M", "count_L", "admit")

#Running bandwidth comparison for count_M, count_L, admit outcome
task2_subgroups <- compare_subgroups(analysis_ds, outcomes_main, cutoff = 101)
write.csv(task2_subgroups, file = "batch_10-31-2025/TASK2-SUBGROUPS.csv", row.names = FALSE)


# ============================================================================
# TASK 3: Comparing medication analyses using slightly different methods:
# ============================================================================

# Scenario-based wrapper - TASK: Compare bandwidth intervals for rdrobust
compare_bws <- function(dat, outcomes, cutoff = 101) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  # Define the four intervals to test
  scen_defs <- tibble::tribble(
    ~scenario, ~method,    ~lower,  ~upper,  ~force_bw,
    "a",       "rdrobust",  100.0,   101.9,   0.59,
    "b",       "rdrobust",  100.0,   101.9,   0.56,
    "c",       "rdrobust",  100.0,   101.9,   0.53,
    "d",       "rdrobust",  100.0,   101.9,   0.50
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
        final_run <- analyze_outcome(df_win, out, cutoff = cutoff, covs = covs_reduced, covs_label = "site_time", method = sc$method, h_override = 0.53)
        bw_source <- "forced_0.53_exceeds_window"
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


#Running bandwidth comparison for count_M, count_L, admit outcome
task3_bw <- compare_bws(analysis_ds, "count_M", cutoff = 101)
write.csv(task3_bw, file = "batch_10-31-2025/TASK3-BW.csv", row.names = FALSE)


#Running bandwidth comparison for count_M, count_L, admit outcome
task3_L <- compare_bws(analysis_ds, "count_L", cutoff = 101)


# ============================================================================
# TASK 4: Count med, labs, and admissions at ages
# ============================================================================

  
  # Create 5-year age bins
  analysis_ds_60 <- analysis_ds %>%
    filter(Age >= 60 & TEMPERATURE >= 100.5 & TEMPERATURE <= 101.5) %>%
    mutate(age = Age,
           age_bin = case_when(
             age >= 60 & age < 65 ~ "60-64",
             age >= 65 & age < 70 ~ "65-69",
             age >= 70 & age < 75 ~ "70-74",
             age >= 75 & age < 80 ~ "75-79",
             age >= 80 & age < 85 ~ "80-84",
             age >= 85 & age < 90 ~ "85-89",
             age >= 90 & age < 95 ~ "95",
             TRUE ~ "95-100"
           )
    )
  
  # Calculate observed and predicted proportions by age bin
  binned_results <- analysis_ds_60 %>%
    group_by(age_bin) %>%
    summarise(      
      count_L = mean(count_L, na.rm = TRUE),
      count_M = mean(count_M, na.rm = TRUE),
      admit = mean(admit, na.rm = TRUE),
      
      .groups = 'drop'
    )
  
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
  

# ============================================================================
# TASK X: Aggregated RDrobust vs. RDrobust
# ============================================================================


#analysis_ds_sample <-
#    analysis_ds %>% group_by(TEMPERATURE) %>%
#    slice_sample(n= 100)
  
  
  
  
collapsed_ds <- aggregate(admit ~ TEMPERATURE, data = analysis_ds, mean)
  
dim(collapsed_ds)

# raw model
analysis_ds_s <- analysis_ds %>% filter(TEMPERATURE >= 99.5 & TEMPERATURE <= 102.5)
out_raw <- rdrobust(analysis_ds_s$admit, analysis_ds_s$TEMPERATURE, c = 101)

summary(out_raw)

# collapsed model
collapsed_ds <- collapsed_ds %>% filter(TEMPERATURE >= 100 & TEMPERATURE <= 102)
out_collapsed <- rdrobust(collapsed_ds$admit, collapsed_ds$TEMPERATURE, c = 101)

summary(out_collapsed)


out_density <- rddensity(analysis_ds_s$TEMPERATURE, c = 101)

plt_density <- rdplotdensity(rdd = out_density,
                             X = analysis_ds_s$TEMPERATURE,
                             type = "both")

rdplot(y=analysis_ds_s$admit, x = analysis_ds_s$TEMPERATURE, c = 101, p = 2)

# Determine ideal bandwidth:
rdbwselect(y=analysis_ds_s$admit, x = analysis_ds_s$TEMPERATURE, c = 101)

# Sensitivity analysis with twice the ideal and half the ideal


# local randomization:
X <- analysis_ds_s$TEMPERATURE
admit <- analysis_ds_s$admit

Z <- analysis_ds_s[, c("female", "non_white", "comorb_sum", "Age", "days_inpatient")]

# Identify the window around the cutoff with the best covariate balanace
out_lr <- rdwinselect(X, Z, seed = 50, wmin = 0.1, wstep = 0.1, cutoff = 101, level = 0.135)  
  
summary(out_lr)

# Use recommended window:

out_randinf <- rdrandinf(admit, X, wl = 100.8, p=1, wr = 101.2, seed = 50, cutoff = 101)

# Use recommended window plus covariates:

out_randinf_c <- rdrandinf(admit, X, wl = 100.8, wr = 101.2, p=1, covariates = Z, seed = 50, cutoff = 101)

# Use recommended window plus covariates and triangular kernel :

out_randinf_ck <- rdrandinf(admit, X, wl = 100.8, wr = 101.2, p=1, kernel = "triangular", covariates = Z, seed = 50, cutoff = 101)

# Sensitivity analyses
rdrandinf(admit, X, wl = 100.7, wr = 101.3, p=1, kernel = "triangular", covariates = Z, seed = 50, cutoff = 101)
rdrandinf(admit, X, wl = 100.6, wr = 101.4, p=1, kernel = "triangular", covariates = Z, seed = 50, cutoff = 101)
rdrandinf(admit, X, wl = 100.5, wr = 101.5, p=1, kernel = "triangular", covariates = Z, seed = 50, cutoff = 101)


## VISN:



































  
  
  
  
  
  
  
  
  
  
  
  
  
  





