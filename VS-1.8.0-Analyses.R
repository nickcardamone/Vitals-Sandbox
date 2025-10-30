# ============================================================================
# VS-1.8.0: Comprehensive Analysis - Multiple Tasks
# ============================================================================
# Combined script: compare rdrobust vs RDHonest for multiple outcomes
# Produces a table with: bandwidth chosen by program, number of observations in bandwidth,
# estimate (95% CI), percent change (relative to mean outcome inside bandwidth)
# 
# TASKS:
#   1. Bandwidth interval comparison (four windows: ±1°F, ±2°F, ±3°F, ±4°F)
#   2. Subgroup analyses with forced bandwidth 0.53°F
#   3. Nursing home stays (30, 60, 90 days)
#   4. Mortality outcomes (7, 14, 30, 60, 90, 365 days)
#   5. ICU stays (any ICU and medical ICU at 30, 60, 90 days)
#   6. Days at home (30, 60, 90 days)
#
# Covariate sets: 
#   - site_time: (site, hour, weekday, month, year)
#   - full: (site, hour, weekday, month, year, Age, comorb_sum, non_white, female)
# ============================================================================

# Load required packages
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
})

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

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
    write.table(row_df, file = file, sep = ",", row.names = FALSE, 
                col.names = write_header, append = !write_header, quote = TRUE)
  }, error = function(e) {
    warning(paste0("Failed to write partial result to ", file, ": ", conditionMessage(e)))
  })
}

# ============================================================================
# CORE ANALYSIS FUNCTION
# ============================================================================
# Run analysis for one outcome and a chosen method. 
# Method chooses bandwidth source: "rdrobust" or "RDHonest"
analyze_outcome <- function(dat, outcome, cutoff = 101, covs = NULL, 
                           covs_label = "site_time", 
                           method = c("rdrobust", "RDHonest"), 
                           h_override = NULL) {
  method <- match.arg(method)
  warn_vec <- character()
  
  capture_warning <- function(expr) {
    withCallingHandlers(expr, warning = function(w) { 
      warn_vec <<- c(warn_vec, conditionMessage(w))
      invokeRestart("muffleWarning") 
    })
  }
  
  if (!(outcome %in% names(dat))) {
    warn_vec <- c(warn_vec, paste0("Outcome not found: ", outcome))
    return(tibble(
      method = method, covs = covs_label, outcome = outcome, 
      bandwidth = NA_real_, n = 0L, eff_obs = 0L, 
      estimate = NA_real_, se = NA_real_, 
      ci_low = NA_real_, ci_high = NA_real_, 
      pct_change = NA_real_, mean_in_bw = NA_real_, 
      warnings = paste(unique(warn_vec), collapse = " | ")
    ))
  }
  
  # Select needed columns and remove NA / NaN / Inf in outcome (y) and TEMPERATURE
  df <- dat %>%
    dplyr::select(TEMPERATURE, y = dplyr::all_of(outcome), dplyr::any_of(covs)) %>%
    dplyr::filter(!is.na(TEMPERATURE) & is.finite(TEMPERATURE) & 
                  !is.na(y) & is.finite(y))
  
  if (!nrow(df)) {
    warn_vec <- c(warn_vec, "No non-missing rows after filtering")
    return(tibble(
      method = method, covs = covs_label, outcome = outcome, 
      bandwidth = NA_real_, n = 0L, eff_obs = 0L, 
      estimate = NA_real_, se = NA_real_, 
      ci_low = NA_real_, ci_high = NA_real_, 
      pct_change = NA_real_, mean_in_bw = NA_real_, 
      warnings = paste(unique(warn_vec), collapse = " | ")
    ))
  }
  
  # --- Method-specific bandwidth selection (fully separated & ensure RDHonest always fits) ---
  bw_use <- NA_real_
  fit_rdh <- NULL
  
  if (method == "rdrobust") {
    # rdrobust bandwidth selection
    if (!is.null(h_override) && is.finite(h_override) && h_override > 0) {
      bw_use <- as.numeric(h_override)
    } else {
      bw_try <- tryCatch(
        rdbwselect(y = df$y, x = df$TEMPERATURE, c = cutoff, 
                  kernel = "triangular", p = 1, masspoints = "adjust")$bws,
        error = function(e) { 
          warn_vec <<- c(warn_vec, paste0("rdbwselect failed: ", conditionMessage(e), 
                                         "; forcing 0.61"))
          c(0.61, 0.61) 
        }
      )
      bw_use <- max(bw_try[1], bw_try[2])
    }
  } else if (method == "RDHonest") {
    # RDHonest bandwidth selection
    cov_formula <- if (is.null(covs) || length(covs) == 0) {
      ""
    } else {
      paste0("|", paste(covs, collapse = "+"))
    }
    fmla <- as.formula(paste0("y ~ TEMPERATURE ", cov_formula))
    vars_needed <- unique(c("y", "TEMPERATURE", 
                           if (is.null(covs)) character() else covs))
    df_rdhonest <- df %>% 
      dplyr::select(dplyr::any_of(vars_needed)) %>% 
      dplyr::filter(complete.cases(.))
    
    if (!nrow(df_rdhonest)) {
      warn_vec <- c(warn_vec, paste0("No complete cases for RDHonest: ", outcome))
      bw_use <- if (!is.null(h_override) && is.finite(h_override) && h_override > 0) {
        as.numeric(h_override)
      } else {
        0.61
      }
    } else {
      # Pre-step to estimate smoothness bound
      pre <- tryCatch(
        RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, 
                          kern = "triangular", M = 1.0, se.method = "EHW"),
        error = function(e) { 
          warn_vec <<- c(warn_vec, paste0("RDHonest pre-step failed: ", conditionMessage(e)))
          NULL 
        }
      )
      
      Mb <- NA_real_
      if (!is.null(pre)) {
        Mb <- tryCatch({
          RDSmoothnessBound(pre, s = 2)$estimate
        }, error = function(e1) {
          warn_vec <<- c(warn_vec, paste0("RDSmoothnessBound(s=2) failed: ", 
                                         conditionMessage(e1), "; retry s=1"))
          tryCatch(
            RDSmoothnessBound(pre, s = 1)$estimate,
            error = function(e2) { 
              warn_vec <<- c(warn_vec, paste0("RDSmoothnessBound(s=1) failed: ", 
                                             conditionMessage(e2)))
              NA_real_ 
            }
          )
        })
      }
      
      Mval <- ifelse(!is.na(Mb) && is.finite(Mb), max(Mb, 1), 1)
      
      # If forced bandwidth provided, fit with that h directly; else let RDHonest choose
      if (!is.null(h_override) && is.finite(h_override) && h_override > 0) {
        fit_rdh <- tryCatch(
          RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, 
                            kern = "triangular", M = Mval, se.method = "EHW", 
                            h = h_override, opt.criterion = "FLCI", sclass = "H"),
          error = function(e) { 
            warn_vec <<- c(warn_vec, paste0("RDHonest forced-h fit failed: ", 
                                           conditionMessage(e)))
            NULL 
          }
        )
        bw_use <- as.numeric(h_override)
      } else {
        fit_rdh <- tryCatch(
          RDHonest::RDHonest(fmla, data = df_rdhonest, cutoff = cutoff, 
                            kern = "triangular", opt.criterion = "FLCI", 
                            M = Mval, se.method = "EHW", sclass = "H"),
          error = function(e) { 
            warn_vec <<- c(warn_vec, paste0("RDHonest fit failed: ", conditionMessage(e)))
            NULL 
          }
        )
        
        if (!is.null(fit_rdh)) {
          # Extract bandwidth from RDHonest object
          bw_candidates <- list(
            tryCatch(fit_rdh$coefficients$bandwidth, error = function(e) NA_real_),
            tryCatch(fit_rdh$bandwidth, error = function(e) NA_real_),
            tryCatch(fit_rdh$coefficients[["bandwidth"]], error = function(e) NA_real_)
          )
          for (b in bw_candidates) { 
            if (!is.na(b) && is.finite(b) && b > 0) { 
              bw_use <- as.numeric(b)
              break 
            } 
          }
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
  in_bw <- df %>% 
    dplyr::filter(TEMPERATURE >= cutoff - bw_use & TEMPERATURE <= cutoff + bw_use)
  n_in_bw <- nrow(in_bw)
  mean_in_bw <- if (n_in_bw > 0) mean(in_bw$y, na.rm = TRUE) else NA_real_
  
  estimate <- se <- ci_low <- ci_high <- NA_real_
  
  if (method == "rdrobust") {
    rd_fit <- capture_warning(tryCatch(
      rdrobust::rdrobust(y = df$y, x = df$TEMPERATURE, c = cutoff, 
                        h = c(bw_use, bw_use), p = 1, 
                        kernel = "triangular", masspoints = "adjust", vce = "hc1"),
      error = function(e) { 
        warn_vec <<- c(warn_vec, paste0("rdrobust failed: ", conditionMessage(e)))
        NULL 
      }
    ))
    
    if (!is.null(rd_fit)) {
      idx <- 1L
      if (!is.null(rd_fit$coef) && length(rd_fit$coef) >= idx) {
        estimate <- as.numeric(rd_fit$coef[idx])
      }
      if (!is.null(rd_fit$se) && length(rd_fit$se) >= idx) {
        se <- as.numeric(rd_fit$se[idx])
      }
      if (!is.null(rd_fit$ci) && nrow(rd_fit$ci) >= idx) { 
        ci_low <- as.numeric(rd_fit$ci[idx, 1])
        ci_high <- as.numeric(rd_fit$ci[idx, 2])
      }
      if ((is.na(ci_low) || is.na(ci_high)) && !is.na(estimate) && !is.na(se)) { 
        ci_low <- estimate - 1.96 * se
        ci_high <- estimate + 1.96 * se
      }
    }
  } else { 
    # RDHonest estimation using final fit (already computed in pipeline)
    if (!is.null(fit_rdh)) {
      est_try <- tryCatch(fit_rdh$coefficients$estimate[1], error = function(e) NA_real_)
      ci_l <- tryCatch(fit_rdh$coefficients$conf.low[1], error = function(e) NA_real_)
      ci_h <- tryCatch(fit_rdh$coefficients$conf.high[1], error = function(e) NA_real_)
      
      if (!is.na(est_try)) estimate <- as.numeric(est_try)
      if (!is.na(ci_l) && !is.na(ci_h)) { 
        ci_low <- as.numeric(ci_l)
        ci_high <- as.numeric(ci_h)
        se <- (ci_high - ci_low) / (2 * 1.96)
      }
    } else {
      warn_vec <- c(warn_vec, "RDHonest fit object unavailable; estimates NA")
    }
  }
  
  pct_change <- ifelse(is.na(mean_in_bw) || mean_in_bw == 0 || is.na(estimate), 
                      NA_real_, 
                      round(100 * estimate / mean_in_bw, 3))
  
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

# ============================================================================
# TASK 1: Bandwidth Interval Comparison
# ============================================================================
# Compare bandwidth intervals for rdrobust
# Tests four temperature windows: ±1°F, ±2°F, ±3°F, ±4°F around 101°F cutoff
compare_bandwidth_intervals <- function(dat, outcomes, cutoff = 101) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  
  # Define the four intervals to test
  scen_defs <- tibble::tribble(
    ~scenario, ~method,    ~lower,  ~upper,  ~force_bw,
    "a",       "rdrobust", 100.0,   101.9,   NA_real_,  # ±1°F window
    "b",       "rdrobust",  99.0,   102.9,   NA_real_,  # ±2°F window
    "c",       "rdrobust",  98.0,   103.9,   NA_real_,  # ±3°F window
    "d",       "rdrobust",  97.0,   104.9,   NA_real_   # ±4°F window
  )
  
  total_models <- length(outcomes) * nrow(scen_defs)
  step <- 0
  pb <- txtProgressBar(min = 0, max = total_models, style = 3)
  rows <- vector("list", total_models)
  
  for (out in outcomes) {
    for (i in seq_len(nrow(scen_defs))) {
      sc <- scen_defs[i, ]
      step <- step + 1
      msg_header <- sprintf("[%d/%d] outcome=%s scenario=%s method=%s", 
                           step, total_models, out, sc$scenario, sc$method)
      message(msg_header, " — filtering window [", sc$lower, ", ", sc$upper, "]")
      start_time <- Sys.time()
      
      # Filter to temperature window
      df_win <- dat %>% 
        dplyr::filter(TEMPERATURE >= sc$lower, TEMPERATURE <= sc$upper)
      
      if (!nrow(df_win)) {
        end_time <- Sys.time()
        elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
        rows[[step]] <- tibble::tibble(
          method = sc$method, covs = "site_time", outcome = out, 
          bandwidth = NA_real_, n = 0L, eff_obs = 0L, 
          estimate = NA_real_, se = NA_real_, 
          ci_low = NA_real_, ci_high = NA_real_, 
          pct_change = NA_real_, mean_in_bw = NA_real_, 
          warnings = "empty window", scenario = sc$scenario, 
          window_lower = sc$lower, window_upper = sc$upper, 
          bandwidth_program = NA_real_, bandwidth_source = NA_character_, 
          start_time = as.character(start_time), 
          end_time = as.character(end_time), time_secs = elapsed
        )
        setTxtProgressBar(pb, step)
        next
      }
      
      # Calculate permitted half-bandwidth (can't exceed window limits)
      permitted_half <- min(cutoff - sc$lower, sc$upper - cutoff)
      
      # Run initial analysis
      init_run <- analyze_outcome(df_win, out, cutoff = cutoff, 
                                 covs = covs_reduced, covs_label = "site_time", 
                                 method = sc$method, h_override = sc$force_bw)
      program_bw <- init_run$bandwidth[1]
      bw_source <- if (!is.na(sc$force_bw)) "forced" else "program"
      final_run <- init_run
      
      # If program-selected bandwidth exceeds window, force to 0.53
      if (is.na(sc$force_bw) && !is.na(program_bw) && program_bw > permitted_half) {
        final_run <- analyze_outcome(df_win, out, cutoff = cutoff, 
                                    covs = covs_reduced, covs_label = "site_time", 
                                    method = sc$method, h_override = 0.53)
        bw_source <- "forced_0.53_exceeds_window"
      }
      
      end_time <- Sys.time()
      elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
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

# ============================================================================
# TASK 2: Subgroup Analysis
# ============================================================================
# Subgroup analysis with forced bandwidth 0.53
compare_subgroups <- function(dat, outcomes, cutoff = 101, forced_bw = 0.53) {
  covs_reduced <- c("site", "hour", "weekday", "month", "year")
  
  # Define subgroups
  subgroup_defs <- list(
    list(name = "whole_sample", filter_expr = NULL),
    list(name = "age_above_65", filter_expr = quote(Age > 65)),
    list(name = "age_below_65", filter_expr = quote(Age <= 65)),
    list(name = "age_above_80", filter_expr = quote(Age > 80)),
    list(name = "race_white", filter_expr = quote(raceeth == "WHITE")),
    list(name = "race_nonwhite", filter_expr = quote(raceeth != "WHITE")),
    list(name = "race_black", filter_expr = quote(raceeth == "BLACK OR AFRICAN AMERICAN")),
    list(name = "elixhauser_above_5", filter_expr = quote(comorb_sum > 5)),
    list(name = "elixhauser_below_5", filter_expr = quote(comorb_sum <= 5)),
    list(name = "elixhauser_above_8", filter_expr = quote(comorb_sum > 8)),
    list(name = "men", filter_expr = quote(gender == "M")),
    list(name = "women", filter_expr = quote(gender == "F")),
    list(name = "sob", filter_expr = quote(sob_cohort == 1))
  )
  
  total_models <- length(outcomes) * length(subgroup_defs)
  step <- 0
  pb <- txtProgressBar(min = 0, max = total_models, style = 3)
  rows <- vector("list", total_models)
  
  for (out in outcomes) {
    for (sg in subgroup_defs) {
      step <- step + 1
      msg_header <- sprintf("[%d/%d] outcome=%s subgroup=%s", 
                           step, total_models, out, sg$name)
      message(msg_header)
      start_time <- Sys.time()
      
      # Apply subgroup filter
      if (is.null(sg$filter_expr)) {
        df_sub <- dat
      } else {
        df_sub <- dat %>% dplyr::filter(!!sg$filter_expr)
      }
      
      if (!nrow(df_sub)) {
        end_time <- Sys.time()
        elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
        rows[[step]] <- tibble::tibble(
          method = "rdrobust", covs = "site_time", outcome = out, 
          bandwidth = forced_bw, n = 0L, eff_obs = 0L, 
          estimate = NA_real_, se = NA_real_, 
          ci_low = NA_real_, ci_high = NA_real_, 
          pct_change = NA_real_, mean_in_bw = NA_real_, 
          warnings = "empty subgroup", subgroup = sg$name, 
          start_time = as.character(start_time), 
          end_time = as.character(end_time), time_secs = elapsed
        )
        setTxtProgressBar(pb, step)
        next
      }
      
      result <- analyze_outcome(df_sub, out, cutoff = cutoff, 
                               covs = covs_reduced, covs_label = "site_time", 
                               method = "rdrobust", h_override = forced_bw)
      
      end_time <- Sys.time()
      elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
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
# DATA LOADING AND PREPARATION
# ============================================================================

# Connect to databases
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# ============================================================================
# TASK 1: Bandwidth interval comparison for meds, labs, and admit
# ============================================================================

message("Loading analysis dataset for TASK 1...")
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 97 & TEMPERATURE <= 104.9 & 
         TEMPERATURE == floor(TEMPERATURE * 10) / 10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Replace NA values with 0 for certain count variables
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0)
)]

outcomes_main <- c("count_M", "count_L", "admit")

message("Running TASK 1: Bandwidth comparison for count_M, count_L, admit outcomes...")
task1_admit <- compare_bandwidth_intervals(analysis_ds, outcomes_main, cutoff = 101)
write.csv(task1_admit, file = "batch_results/TASK1_bandwidth_comparison_ADMIT.csv", 
          row.names = FALSE)
message("TASK 1 complete. Results saved to batch_results/TASK1_bandwidth_comparison_ADMIT.csv")

# ============================================================================
# LOAD EXPANDED DATASET FOR TASKS 2-6
# ============================================================================

message("Loading expanded analysis dataset for TASKS 2-6...")
analysis_ds_2 <- open_dataset("parquet/analysis_dataset_filtered.parquet")

# Load death dates
death_dates <- open_dataset("parquet/ed_visits_vitals.parquet") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), 
            DeathDate, 
            PatientVisitReason)

analysis_ds_2 <- analysis_ds_2 %>% 
  filter(TEMPERATURE >= 99 & TEMPERATURE <= 102.9 & 
         TEMPERATURE == floor(TEMPERATURE * 10) / 10) %>% 
  inner_join(death_dates, by = "EDISLogSID") %>%
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Read in shortness of breath (SOB) terms
sob <- read.csv("sob.csv")

# Create SOB cohort indicator in analysis_ds
# Case-insensitive matching of VisitReason against SOB lookup table
analysis_ds_2 <- analysis_ds_2 %>%
  mutate(
    sob_cohort = if_else(
      tolower(iconv(PatientVisitReason, to = "UTF-8", sub = ""))
      %in% tolower(iconv(sob$visit_reason, to = "UTF-8", sub = "")),
      1, 
      0
    )
  )

# Summary statistics
message(sprintf("SOB cohort identified: %d patients (%.1f%%)", 
                sum(analysis_ds_2$sob_cohort, na.rm = TRUE),
                100 * mean(analysis_ds_2$sob_cohort, na.rm = TRUE)))

# Create crosswalk to add PatientICN:
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(analysis_ds_2 %>% select(PatientSID) %>% distinct(), 
             by = "PatientSID", copy = TRUE)

icns <- cw_sid %>% select(PatientICN) %>% distinct()

cw_icn <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(icns, by = "PatientICN", copy = TRUE) %>%
  collect()

# ============================================================================
# MORTALITY OUTCOMES
# ============================================================================
# Add DeathDate to dataset and create mortality outcomes.
setDT(analysis_ds_2)
analysis_ds_2 <- analysis_ds_2[, `:=`(
  dead7 = if_else(!is.na(DeathDate) & 
                  difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 7, 1, 0),
  dead14 = if_else(!is.na(DeathDate) & 
                   difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 14, 1, 0),
  dead30 = if_else(!is.na(DeathDate) & 
                   difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 30, 1, 0),
  dead60 = if_else(!is.na(DeathDate) & 
                   difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 60, 1, 0),
  dead90 = if_else(!is.na(DeathDate) & 
                   difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 90, 1, 0),
  dead365 = if_else(!is.na(DeathDate) & 
                    difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 365, 1, 0)
)]

# ============================================================================
# ICU DATA EXTRACTION (TASK 5)
# ============================================================================
# Pull ICU stays from inpatient specialty transfers
# Medical ICU = PTFCode 12
# Any ICU = PTFCode in (63, 12, 13)
dim_treating <- tbl(con_cdw, in_schema('Dim', 'TreatingSpecialty')) %>%
  select(TreatingSpecialtySID, Sta3n, SpecialtySID) %>% 
  collect()

dim_specialty <- tbl(con_cdw, in_schema('Dim', 'Specialty')) %>%
  select(SpecialtySID, Sta3n, PTFCode) %>%
  filter(!is.na(PTFCode) & PTFCode %in% c('12', '13', '63')) %>% 
  collect()

dim_treating <- dim_treating %>% 
  inner_join(dim_specialty, c("SpecialtySID", "Sta3n"))

icu_data <- tbl(con_vinci, in_schema('Src', 'Inpat_SpecialtyTransfer')) %>%
  select(
    TreatingSpecialtySID,
    Sta3n,
    PatientSID,
    SpecialtyTransferDateTime
  ) %>%
  inner_join(dim_treating, by = c("TreatingSpecialtySID", "Sta3n"), copy = TRUE) %>%
  inner_join(cw_icn, by = "PatientSID", copy = TRUE) %>%
  mutate(
    medical_icu = if_else(PTFCode == '12', 1, 0),
    any_icu = 1
  ) %>% 
  collect()

# Join ICU data with analysis dataset to create ICU outcome variables
analysis_ds_compl <- analysis_ds_2 %>%
  select(EDISLogSID, PatientSID, PatientArrivalDateTime) %>%
  left_join(cw_icn %>% select(-Sta3n), by = "PatientSID", copy = TRUE)

analysis_ds_with_icu <- icu_data %>% 
  select(PatientICN, SpecialtyTransferDateTime, medical_icu, any_icu) %>%
  left_join(analysis_ds_compl, by = "PatientICN") %>%
  mutate(days_to_icu = as.numeric(difftime(SpecialtyTransferDateTime, 
                                           PatientArrivalDateTime, units = "days")))

setDT(analysis_ds_with_icu)
analysis_ds_with_icu <- analysis_ds_with_icu[, `:=`(
  icu_any_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30, 1, 0),
  icu_any_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60, 1, 0),
  icu_any_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90, 1, 0),
  icu_medical_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30 & medical_icu == 1, 1, 0),
  icu_medical_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60 & medical_icu == 1, 1, 0),
  icu_medical_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90 & medical_icu == 1, 1, 0)
)]

analysis_ds_with_icu <- analysis_ds_with_icu %>% 
  group_by(EDISLogSID) %>% 
  summarize(
    icu_any_30 = max(icu_any_30),
    icu_any_60 = max(icu_any_60),
    icu_any_90 = max(icu_any_90),
    icu_medical_30 = max(icu_medical_30),
    icu_medical_60 = max(icu_medical_60),
    icu_medical_90 = max(icu_medical_90)
  )

analysis_ds_with_icu %>% write.parquet("parquet/analysis_ds_with_icu.parquet")
message("ICU data saved to parquet/analysis_ds_with_icu.parquet")

# ============================================================================
# NURSING HOME DATA EXTRACTION
# ============================================================================
message("Extracting nursing home data...")

nh_specialty <- tbl(con_cdw, in_schema('Dim', 'Specialty')) %>%
  filter(
    PTFCode %in% c('1A', '1B', '1C') | 
      SpecialtyIEN %in% c('64', '80', '81', '95', '96') |
      SpecialtyIEN %in% c('42', '43', '44', '45', '46', '47', '66', '67', '68', '69')
  ) %>% 
  collect()

nursing_home_data <- 
  tbl(con_vinci, in_schema('Src', 'Inpat_Inpatient')) %>%
  select(
    InpatientSID,
    PatientSID,
    Sta3n,
    AdmitDateTime,
    DischargeDateTime,
    DischargeSpecialtySID
  ) %>%
  left_join(
    nh_specialty,
    by = c("DischargeSpecialtySID" = "SpecialtySID"), copy = TRUE
  ) %>%
  inner_join(cw_icn, by = "PatientSID", copy = TRUE) %>%
  collect() %>%
  mutate(nursing_home_stay = 1)

analysis_ds_with_nh <- nursing_home_data %>% 
  select(PatientICN, AdmitDateTime, nursing_home_stay) %>%
  left_join(analysis_ds_compl, by = "PatientICN") %>%
  mutate(days_to_nh = as.numeric(difftime(AdmitDateTime, PatientArrivalDateTime, 
                                          units = "days")))

setDT(analysis_ds_with_nh)
analysis_ds_with_nh <- analysis_ds_with_nh[, `:=`(
  nh_stay_30 = if_else(days_to_nh >= 0 & days_to_nh <= 30, 1, 0),
  nh_stay_60 = if_else(days_to_nh >= 0 & days_to_nh <= 60, 1, 0),
  nh_stay_90 = if_else(days_to_nh >= 0 & days_to_nh <= 90, 1, 0)
)]

analysis_ds_with_nh <- analysis_ds_with_nh %>% 
  group_by(EDISLogSID) %>% 
  summarize(
    nh_stay_30 = max(nh_stay_30),
    nh_stay_60 = max(nh_stay_60),
    nh_stay_90 = max(nh_stay_90)
  )

analysis_ds_with_nh %>% write.parquet("parquet/analysis_ds_with_nh.parquet")
message("Nursing home data saved to parquet/analysis_ds_with_nh.parquet")

# ============================================================================
# DAYS AT HOME CALCULATION
# ============================================================================
message("Calculating days at home...")

# Calculate days spent at home (not in healthcare facility) within 30, 60, 90 days

# Get all inpatient stays to calculate total days in facility
inpat_days <- tbl(con_vinci, in_schema('Src', 'Inpat_Inpatient')) %>%
  select(
    InpatientSID,
    PatientSID,
    Sta3n,
    AdmitDateTime,
    DischargeDateTime
  ) %>%
  inner_join(cw_icn, by = "PatientSID", copy = TRUE) %>%
  collect()

analysis_ds_inpat_days <- inpat_days %>% 
  select(PatientICN, AdmitDateTime, DischargeDateTime) %>%
  left_join(analysis_ds_compl, by = "PatientICN")

analysis_ds_inpat_days <- analysis_ds_inpat_days %>% 
  filter(!is.na(AdmitDateTime) & !is.na(DischargeDateTime)) %>% 
  distinct()

analysis_ds_inpat_days <- analysis_ds_inpat_days %>% 
  filter(PatientArrivalDateTime >= AdmitDateTime)

# Calculate days at home for each patient by computing overlap between inpatient stay 
# and observation windows:
setDT(analysis_ds_inpat_days)
analysis_ds_inpat_days <- analysis_ds_inpat_days[, `:=`(
  days_overlap_30 = pmax(0, pmin(
    as.numeric(difftime(
      pmin(DischargeDateTime, PatientArrivalDateTime + days(30), na.rm = TRUE), 
      pmax(AdmitDateTime, PatientArrivalDateTime, na.rm = TRUE), 
      units = "days"
    )), 30)),
  days_overlap_60 = pmax(0, pmin(
    as.numeric(difftime(
      pmin(DischargeDateTime, PatientArrivalDateTime + days(60), na.rm = TRUE), 
      pmax(AdmitDateTime, PatientArrivalDateTime, na.rm = TRUE), 
      units = "days"
    )), 60)),
  days_overlap_90 = pmax(0, pmin(
    as.numeric(difftime(
      pmin(DischargeDateTime, PatientArrivalDateTime + days(90), na.rm = TRUE), 
      pmax(AdmitDateTime, PatientArrivalDateTime, na.rm = TRUE), 
      units = "days"
    )), 90))
)]

analysis_ds_inpat_days <- analysis_ds_inpat_days[, `:=`(
  days_alive_30 = if_else(!is.na(DeathDate), 
                          pmin(30, pmax(0, as.numeric(difftime(DeathDate, 
                                                               PatientArrivalDateTime, 
                                                               units = "days")))), 30),
  days_alive_60 = if_else(!is.na(DeathDate), 
                          pmin(60, pmax(0, as.numeric(difftime(DeathDate, 
                                                               PatientArrivalDateTime, 
                                                               units = "days")))), 60),
  days_alive_90 = if_else(!is.na(DeathDate), 
                          pmin(90, pmax(0, as.numeric(difftime(DeathDate, 
                                                               PatientArrivalDateTime, 
                                                               units = "days")))), 90)
)]

analysis_ds_inpat_days_sum <- analysis_ds_inpat_days %>%
  group_by(EDISLogSID) %>%
  summarize(
    total_inpat_days_30 = sum(days_overlap_30),
    total_inpat_days_60 = sum(days_overlap_60),
    total_inpat_days_90 = sum(days_overlap_90),
    days_alive_30 = first(days_alive_30),
    days_alive_60 = first(days_alive_60),
    days_alive_90 = first(days_alive_90)
  )

# Days at home = days alive - days in facility
analysis_ds_inpat_days_sum <- analysis_ds_inpat_days_sum %>%
  mutate(
    days_home_30 = round(pmax(0, pmin(30, days_alive_30 - total_inpat_days_30)), 1),
    days_home_60 = round(pmax(0, pmin(60, days_alive_60 - total_inpat_days_60)), 1),
    days_home_90 = round(pmax(0, pmin(90, days_alive_90 - total_inpat_days_90)), 1)
  )

analysis_ds_inpat_days_sum %>% write_parquet("parquet/analysis_ds_inpat_days_sum.parquet")

# ============================================================================
# TASK 2: Subgroup analysis with forced bandwidth 0.53
# ============================================================================
message("Running TASK 2: Subgroup analysis...")

task2_admit <- compare_subgroups(analysis_ds_2, outcomes_main, cutoff = 101, forced_bw = 0.53)
write.csv(task2_admit, file = "batch_results/TASK2_subgroups_outcomes_main.csv", 
          row.names = FALSE)
message("TASK 2 complete. Results saved to batch_results/TASK2_subgroups_outcomes_main.csv")

# ============================================================================
# TASK 3: Nursing home stays (BW=0.53)
# ============================================================================

outcomes_nh <- c(
  "nh_stay_30",
  "nh_stay_60",
  "nh_stay_90"
)

analysis_ds_with_nh <- open_dataset("parquet/analysis_ds_with_nh.parquet") %>% collect()

analysis_ds_2 <- analysis_ds_2 %>% 
  left_join(analysis_ds_with_nh, by = "EDISLogSID") %>%
  mutate(nh_stay_30 = coalesce(nh_stay_30, 0),
         nh_stay_60 = coalesce(nh_stay_60, 0),
         nh_stay_90 = coalesce(nh_stay_90, 0))

covs_reduced <- c("site", "hour", "weekday", "month", "year")
task3_results <- vector("list", length(outcomes_nh))

for (i in seq_along(outcomes_nh)) {
  out <- outcomes_nh[i]
  message(sprintf("Running analysis for %s...", out))
  task3_results[[i]] <- analyze_outcome(analysis_ds_2, 
                                        out, 
                                        cutoff = 101, 
                                        covs = covs_reduced, 
                                        covs_label = "site_time",
                                        method = "rdrobust", 
                                        h_override = 0.53)
}

task3_nh <- bind_rows(task3_results)
write.csv(task3_nh, file = "batch_results/TASK3_nursing_home.csv", row.names = FALSE)
# ============================================================================
# TASK 4: Mortality outcomes (BW=0.53)
# ============================================================================
outcomes_mortality <- c(
  "dead7",
  "dead14",
  "dead30",
  "dead60",
  "dead90",
  "dead365"
)

task4_results <- vector("list", length(outcomes_mortality))
for (i in seq_along(outcomes_mortality)) {
  out <- outcomes_mortality[i]
  message(sprintf("Running analysis for %s...", out))
  task4_results[[i]] <- analyze_outcome(analysis_ds_2, 
                                        out, 
                                        cutoff = 101, 
                                        covs = covs_reduced, 
                                        covs_label = "site_time", 
                                        method = "rdrobust",
                                        h_override = 0.53)
}
task4_mortality <- bind_rows(task4_results)
write.csv(task4_mortality, file = "batch_results/TASK4_mortality.csv", row.names = FALSE)
# ============================================================================
# TASK 5: ICU stays (BW=0.53)
# ============================================================================
outcomes_icu <- c(
  "icu_any_30",
  "icu_any_60",
  "icu_any_90",
  "icu_medical_30",
  "icu_medical_60",
  "icu_medical_90"
)

analysis_ds_with_icu <- open_dataset("parquet/analysis_ds_with_icu.parquet") %>% collect()

analysis_ds_2 <- analysis_ds_2 %>% 
  left_join(analysis_ds_with_icu, by = "EDISLogSID") %>%
  mutate(icu_any_30 = coalesce(icu_any_30, 0),
         icu_any_60 = coalesce(icu_any_60, 0),
         icu_any_90 = coalesce(icu_any_90, 0),
         icu_medical_30 = coalesce(icu_medical_30, 0),
         icu_medical_60 = coalesce(icu_medical_60, 0),
         icu_medical_90 = coalesce(icu_medical_90, 0))

task5_results <- vector("list", length(outcomes_icu))
for (i in seq_along(outcomes_icu)) {
  out <- outcomes_icu[i]
  message(sprintf("Running analysis for %s...", out))
  task5_results[[i]] <- analyze_outcome(analysis_ds_2, out, cutoff = 101, 
                                        covs = covs_reduced, 
                                        covs_label = "site_time", 
                                        method = "rdrobust", 
                                        h_override = 0.53)
}

task5_icu <- bind_rows(task5_results)
write.csv(task5_icu, file = "batch_results/TASK5_icu_stays.csv", row.names = FALSE)

# ============================================================================
# TASK 6: Days at home (BW=0.53)
# ============================================================================
outcomes_days_home <- c(
  "days_home_30",
  "days_home_60",
  "days_home_90"
)

analysis_ds_inpat_days_sum <- open_dataset("parquet/analysis_ds_inpat_days_sum.parquet") %>% 
  collect()

analysis_ds_2 <- analysis_ds_2 %>% 
  left_join(analysis_ds_inpat_days_sum, by = "EDISLogSID") %>%
  mutate(days_home_30 = coalesce(days_home_30, 0),
         days_home_60 = coalesce(days_home_60, 0),
         days_home_90 = coalesce(days_home_90, 0))

task6_results <- vector("list", length(outcomes_days_home))
for (i in seq_along(outcomes_days_home)) {
  out <- outcomes_days_home[i]
  message(sprintf("Running analysis for %s...", out))
  task6_results[[i]] <- analyze_outcome(analysis_ds_2, 
                                        out, 
                                        cutoff = 101, 
                                        covs = covs_reduced, 
                                        covs_label = "site_time", 
                                        method = "rdrobust", 
                                        h_override = 0.53)
}

task6_days_home <- bind_rows(task6_results)
write.csv(task6_days_home, file = "batch_results/TASK6_days_at_home.csv", row.names = FALSE)