
## Vitals Sandbox
## Create publication exhibits and appendices
## Nick Cardamone
## Created date: 1/20/2026
## Last updated: 4/22/2026

# --- Load Libraries ---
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
  library(ggplot2)
  library(grDevices)
  library(ggh4x)
  library(patchwork)
  library(table1)
  library(scales)
  library(forestploter)
  library(grid)
})

# --- Output directories ---
output_dir <- "VS-3 Publication Analyses/output_march12"
data_dir   <- "VS-3 Publication Analyses/data_march12"
dir   <- "VS-3 Publication Analyses"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir,   recursive = TRUE, showWarnings = FALSE)

# --- Science journal figure formatting theme ---
theme_science <- function(base_size = 9) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "Helvetica"),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.title.position = "plot",
      axis.title = ggplot2::element_text(size = base_size),
      axis.text  = ggplot2::element_text(size = base_size - 1),
      strip.text = ggplot2::element_text(size = base_size),
      legend.position = "none",
      panel.grid.minor = ggplot2::element_blank()
    )
}

# Custom 'not in' operator
'%!in%' <- function(x,y)!('%in%'(x,y))

# ─── Core RD Analysis Function ─────────────────────────────────────────────────
# Unified function — the ONLY difference between NULL, TIME, and DEMO_TIME is
# which covariates are passed to rdrobust().  We keep hardcoded cbind() calls
# because rdrobust rejects list/formula interfaces for `covs`.

analyze_outcome <- function(dat, outcome, cutoff = 101,
                            model = c("NULL", "TIME", "DEMO_TIME"),
                            covs_label = "site_time",
                            method = "rdrobust",
                            h_override = 0.56,
                            plot_mode = "raw") {
  # plot_mode: character vector — any combination of "raw", "adjusted", "anchored".
  #   "raw"      — triangular-kernel lm on raw y (default).
  #   "adjusted" — partial out model covariates before fitting; dots reflect adjusted y.
  #   "anchored" — raw y fit; right-side line shifted so gap at cutoff == rdrobust estimate.
  # Multiple modes (e.g. plot_mode = c("raw","anchored")) overlay both in fitted_values_df,
  # distinguished by the `plot_mode` column.
  model  <- match.arg(model)
  method <- match.arg(method)
  warn_vec <- character()
  capture_warning <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      warn_vec <<- c(warn_vec, conditionMessage(w)); invokeRestart("muffleWarning")
    })
  }
  
  # --- guard: outcome not found ---
  empty_summary <- function() {
    tibble(method = method, covs = covs_label, outcome = outcome,
           bandwidth = NA_real_,
           n_total = 0L, mean_total = NA_real_, sd_total = NA_real_,
           n_in_bw = 0L, mean_in_bw = NA_real_, sd_in_bw = NA_real_,
           n_below_cutoff = 0L, mean_below_cutoff = NA_real_, sd_below_cutoff = NA_real_,
           n_at_or_above_cutoff = 0L, mean_at_or_above_cutoff = NA_real_, sd_at_or_above_cutoff = NA_real_,
           estimate = NA_real_, se = NA_real_, p_value = NA_real_,
           ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_,
           warnings = paste(unique(warn_vec), collapse = " | "))
  }
  
  if (!(outcome %in% names(dat))) {
    warn_vec <- c(warn_vec, paste0("Outcome not found: ", outcome))
    return(list(summary = empty_summary(), fitted_values = NULL, raw_means = NULL))
  }
  
  df <- dat
  names(df)[names(df) == outcome] <- "y"
  
  if (!nrow(df)) {
    warn_vec <- c(warn_vec, "No non-missing rows after filtering")
    return(list(summary = empty_summary(), fitted_values = NULL, raw_means = NULL))
  }
  
  # --- raw means across all temps ---
  raw_means_df <- df %>%
    dplyr::group_by(TEMPERATURE) %>%
    dplyr::summarize(y_raw_mean = mean(y, na.rm = TRUE),
                     n_obs_raw  = dplyr::n(), .groups = "drop") %>%
    dplyr::arrange(TEMPERATURE)
  
  bw_use <- h_override
  
  # --- within-bandwidth statistics ---
  in_bw <- df %>% dplyr::filter(TEMPERATURE >= cutoff - bw_use & TEMPERATURE <= cutoff + bw_use)
  n_in_bw    <- nrow(in_bw)
  mean_in_bw <- if (n_in_bw > 0) mean(in_bw$y, na.rm = TRUE) else NA_real_
  sd_in_bw   <- if (n_in_bw > 1) sd(in_bw$y,   na.rm = TRUE) else NA_real_
  
  left_w  <- in_bw[in_bw$TEMPERATURE <  cutoff, , drop = FALSE]
  right_w <- in_bw[in_bw$TEMPERATURE >= cutoff, , drop = FALSE]
  
  mean_below_cutoff       <- if (nrow(left_w)  > 0) mean(left_w$y,  na.rm = TRUE) else NA_real_
  sd_below_cutoff         <- if (nrow(left_w)  > 1) sd(left_w$y,    na.rm = TRUE) else NA_real_
  n_below_cutoff          <- as.integer(nrow(left_w))
  mean_at_or_above_cutoff <- if (nrow(right_w) > 0) mean(right_w$y, na.rm = TRUE) else NA_real_
  sd_at_or_above_cutoff   <- if (nrow(right_w) > 1) sd(right_w$y,   na.rm = TRUE) else NA_real_
  n_at_or_above_cutoff    <- as.integer(nrow(right_w))
  
  # --- RD estimate via rdrobust (run before fitted values to support "anchored" mode) ---
  estimate <- se <- ci_low <- ci_high <- NA_real_
  
  if (method == "rdrobust") {
    covs_matrix <- switch(model,
                          "NULL"      = NULL,
                          "TIME"      = cbind(df$site, df$hour, df$weekday, df$month, df$year),
                          "DEMO_TIME" = cbind(df$site, df$hour, df$weekday, df$month, df$year,
                                              df$age_bin, df$comorb_sum, df$raceeth, df$female)
    )
    rd_fit <- capture_warning(tryCatch(
      rdrobust::rdrobust(y = df$y, x = df$TEMPERATURE, c = cutoff,
                         covs = covs_matrix,
                         h = c(bw_use, bw_use), p = 1,
                         kernel = "uniform", masspoints = "adjust", vce = "hc1"),
      error = function(e) { warn_vec <<- c(warn_vec, paste0("rdrobust failed: ", conditionMessage(e))); NULL }
    ))
    if (!is.null(rd_fit)) {
      idx <- 1L
      if (!is.null(rd_fit$coef) && length(rd_fit$coef) >= idx) estimate <- as.numeric(rd_fit$coef[idx])
      if (!is.null(rd_fit$se)   && length(rd_fit$se)   >= idx) se       <- as.numeric(rd_fit$se[idx])
      if (!is.null(rd_fit$ci)   && nrow(rd_fit$ci)     >= idx) { ci_low <- as.numeric(rd_fit$ci[idx, 1]); ci_high <- as.numeric(rd_fit$ci[idx, 2]) }
      if ((is.na(ci_low) || is.na(ci_high)) && !is.na(estimate) && !is.na(se)) { ci_low <- estimate - 1.96 * se; ci_high <- estimate + 1.96 * se }
    }
  }
  
  # --- Covariate formula for "adjusted" mode (keyed on model) ---
  adj_cov_vars <- switch(model,
                         "NULL"      = NULL,
                         "TIME"      = c("site", "hour", "weekday", "month", "year"),
                         "DEMO_TIME" = c("site", "hour", "weekday", "month", "year", "age_bin", "comorb_sum", "raceeth", "female")
  )
  
  # --- local-linear fitted values — one pass per requested plot_mode ---
  tri_w <- function(z) { u <- abs((z - cutoff) / bw_use); ifelse(u <= 1, 1 - u, 0) }
  
  unique_temps <- sort(unique(in_bw$TEMPERATURE))
  left_temps   <- unique_temps[unique_temps <  cutoff]
  right_temps  <- unique_temps[unique_temps >= cutoff]
  if (length(left_temps)  > 0 && max(left_temps)  < cutoff) left_temps  <- c(left_temps,  cutoff)
  if (length(right_temps) > 0 && min(right_temps) > cutoff) right_temps <- c(cutoff, right_temps)
  
  fitted_list <- lapply(plot_mode, function(pm) {
    
    # Compute y_plot for this mode
    y_plot <- in_bw$y
    if (pm == "adjusted" && !is.null(adj_cov_vars)) {
      adj_f <- as.formula(paste("y ~", paste(adj_cov_vars, collapse = " + ")))
      cov_fit_adj <- tryCatch(lm(adj_f, data = in_bw), error = function(e) NULL)
      if (!is.null(cov_fit_adj))
        y_plot <- residuals(cov_fit_adj) + mean(in_bw$y, na.rm = TRUE)
    }
    
    lw <- left_w;  lw$y_plot  <- y_plot[in_bw$TEMPERATURE <  cutoff]
    rw <- right_w; rw$y_plot  <- y_plot[in_bw$TEMPERATURE >= cutoff]
    
    fl <- fr <- NULL
    if (nrow(lw) >= 5) {
      lw$xc <- lw$TEMPERATURE - cutoff
      fl <- tryCatch(lm(y_plot ~ xc, lw, weights = tri_w(lw$TEMPERATURE)), error = function(e) NULL)
    }
    if (nrow(rw) >= 5) {
      rw$xc <- rw$TEMPERATURE - cutoff
      fr <- tryCatch(lm(y_plot ~ xc, rw, weights = tri_w(rw$TEMPERATURE)), error = function(e) NULL)
    }
    if (is.null(fl) && is.null(fr)) return(NULL)
    
    ldf <- rdf <- NULL
    if (!is.null(fl) && length(left_temps) > 0) {
      ldf <- data.frame(TEMPERATURE = left_temps, xc = left_temps - cutoff)
      ldf$y_fitted <- predict(fl, ldf); ldf$side <- "left"
    }
    if (!is.null(fr) && length(right_temps) > 0) {
      rdf <- data.frame(TEMPERATURE = right_temps, xc = right_temps - cutoff)
      rdf$y_fitted <- predict(fr, rdf); rdf$side <- "right"
    }
    fvdf <- dplyr::bind_rows(ldf, rdf)
    
    # "anchored": shift entire right-side line so gap at cutoff == estimate
    if (pm == "anchored" && !is.na(estimate) && !is.null(fl) && !is.null(fr)) {
      left_int  <- as.numeric(predict(fl, data.frame(xc = 0)))
      right_int <- as.numeric(predict(fr, data.frame(xc = 0)))
      shift <- (left_int + estimate) - right_int
      fvdf <- fvdf %>% dplyr::mutate(y_fitted = ifelse(side == "right", y_fitted + shift, y_fitted))
    }
    
    # Observed dots at each unique temperature (mean of y_plot)
    temp_means <- data.frame(TEMPERATURE = in_bw$TEMPERATURE, y_plot_val = y_plot) %>%
      dplyr::group_by(TEMPERATURE) %>%
      dplyr::summarize(y_observed = mean(y_plot_val, na.rm = TRUE), n_obs = dplyr::n(), .groups = "drop")
    
    fvdf %>%
      dplyr::left_join(temp_means, by = "TEMPERATURE") %>%
      dplyr::mutate(plot_mode = pm) %>%
      dplyr::select(TEMPERATURE, y_fitted, y_observed, n_obs, side, plot_mode)
  })
  
  fitted_values_df <- dplyr::bind_rows(fitted_list)
  if (nrow(fitted_values_df) == 0) fitted_values_df <- NULL
  
  pct_change <- ifelse(is.na(mean_in_bw) || mean_in_bw == 0 || is.na(estimate), NA_real_, round(100 * estimate / mean_in_bw, 2))
  p_value    <- ifelse(is.na(estimate) || is.na(se) || se == 0, NA_real_, 2 * (1 - pnorm(abs(estimate / se))))
  
  n_total    <- nrow(df)
  mean_total <- if (n_total > 0) mean(df$y, na.rm = TRUE) else NA_real_
  sd_total   <- if (n_total > 1) sd(df$y, na.rm = TRUE)   else NA_real_
  
  summary_result <- tibble(
    method = method, covs = covs_label, outcome = outcome, bandwidth = bw_use,
    n_total = as.integer(n_total), mean_total = mean_total, sd_total = sd_total,
    n_in_bw = as.integer(n_in_bw), mean_in_bw = mean_in_bw, sd_in_bw = sd_in_bw,
    n_below_cutoff = n_below_cutoff, mean_below_cutoff = mean_below_cutoff, sd_below_cutoff = sd_below_cutoff,
    n_at_or_above_cutoff = n_at_or_above_cutoff, mean_at_or_above_cutoff = mean_at_or_above_cutoff, sd_at_or_above_cutoff = sd_at_or_above_cutoff,
    estimate = estimate, se = se, p_value = p_value, ci_low = ci_low, ci_high = ci_high,
    pct_change = pct_change,
    warnings = if (length(warn_vec)) paste(unique(warn_vec), collapse = " | ") else NA_character_
  )
  
  list(summary = summary_result, fitted_values = fitted_values_df, raw_means = raw_means_df)
}

# --- Backward-compatible wrappers (thin shims) ---
analyze_outcome_NULL      <- function(dat, outcome, ...) analyze_outcome(dat, outcome, model = "NULL",      ...)
analyze_outcome_TIME      <- function(dat, outcome, ...) analyze_outcome(dat, outcome, model = "TIME",      ...)
analyze_outcome_DEMO_TIME <- function(dat, outcome, ...) analyze_outcome(dat, outcome, model = "DEMO_TIME", ...)

# --- Batch runner (simplified — delegates to unified function) ---
run_outcome_batch <- function(df, outcomes, cutoff = 101, bw = 0.56,
                              model = "NULL", covs_label = "site_time",
                              method = "rdrobust", plot_mode = "raw") {
  purrr::map_dfr(outcomes, function(outcome) {
    res <- analyze_outcome(df, outcome, cutoff = cutoff, model = model,
                           covs_label = covs_label, method = method,
                           h_override = bw, plot_mode = plot_mode)
    res$summary
  })
}

# Connect to databases:

# ---  Data Loading and Setup ---
# Connect to databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))

# Load analyitcal dataset:

analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

# Trim sample to 100 to 102; remove TEMPERATURE readings that are too precise (e.g. 100.21, 100.32, etc.)
analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 100 & TEMPERATURE <= 102 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0),
                male = if_else(gender == "M", 1, 0),
                white = if_else(raceeth == "WHITE", 1, 0)) %>%
  collect()

# Select medication outcomes:

med_outcomes <- open_dataset("VS-3 Publication Analyses/working/med_outcomes_april24.parquet") %>% collect()

# Select lab outcomes:

lab_outcomes <- open_dataset("VS-3 Publication Analyses/working/lab_outcomes_april24.parquet") %>% collect()

# Select C.diff diagnosis outcomes:
# Need to change this so its dx diff 30.
cdiff_dx <- open_dataset("parquet/cdiff_analysis.parquet") %>% 
  select(EDISLogSID, cdiff_30d) %>% 
  collect()

# Select radiology imaging outcomes:
rads_outcomes <- open_dataset("VS-3 Publication Analyses/working/rads_outcomes_april22.parquet") %>% collect()

# Select ICU outcomes
analysis_ds_with_icu <- open_dataset("P:/ORD_Schwartz_202412057D/nick/Vitals Sandbox/R/Vitals-Sandbox/parquet/analysis_ds_with_icu.parquet") %>% 
  select(EDISLogSID, icu_any_30, icu_medical_30) %>% 
  collect() 

# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds_with_icu)
analysis_ds_with_icu <- analysis_ds_with_icu[, `:=`(
  icu_any_30 = coalesce(icu_any_30, 0), 
  icu_medical_30 = coalesce(icu_medical_30, 0)
)]

# Join all the outcome datasets together with the analytical dataset:
analysis_ds <- analysis_ds %>%
  left_join(med_outcomes, by = "EDISLogSID") %>%
  left_join(lab_outcomes, by = "EDISLogSID") %>%
  left_join(rads_outcomes, by = "EDISLogSID") %>%
  left_join(cdiff_dx, by = "EDISLogSID") %>%
  left_join(analysis_ds_with_icu, by = "EDISLogSID")

# Preprocess: if value is NA, replace with 0. 
analysis_ds <- analysis_ds %>% 
  transmute(EDISLogSID, 
            PatientSID, 
            PatientArrivalDateTime,
            Age, 
            comorb_sum = coalesce(comorb_sum, 0), 
            days_inpatient, 
            site, 
            provider_id,
            hour, weekday, month, year, 
            TEMPERATURE, 
            count_L = coalesce(count_L, 0),
            count_R = coalesce(count_R, 0),
            count_M = coalesce(count_M, 0), 
            admit,
            cdiff_30d = coalesce(cdiff_30d, 0),
            raceeth, non_white, female, male, white,
            is_any_abx = coalesce(is_any_abx, 0), 
            is_top3 = coalesce(is_top3, 0), 
            is_sodium_chloride = coalesce(is_sodium_chloride, 0), 
            is_acetaminophen= coalesce(is_acetaminophen, 0), 
            is_ondansetron= coalesce(is_ondansetron, 0),
            is_prednisone= coalesce(is_prednisone, 0),
            is_Blood_Culture= coalesce(is_Blood_Culture, 0), 
            is_CBC= coalesce(is_CBC, 0),
            is_Lactate= coalesce(is_Lactate, 0), 
            is_UA= coalesce(is_UA, 0),
            is_MRI = coalesce(is_MRI, 0),
            is_CT = coalesce(is_CT, 0),
            is_CT_MRI = coalesce(is_CT_MRI, 0),
            dead30, 
            icu_any_30 = coalesce(icu_any_30, 0), 
            icu_medical_30 = coalesce(icu_medical_30, 0)
  )

# Add Sta3n:
analysis_ds <- analysis_ds %>% 
  left_join(cw_sid %>% select(PatientICN, PatientSID) %>% distinct() %>% collect(), by = "PatientSID")

# Key parameters:

cutoff = 101 # cutoff
method = "rdrobust"  # method
bw = 0.56 # bandwidth

# Rename analysis_ds to df
df = analysis_ds

# Binned age
age_breaks <- c(-Inf, 25, seq(30, 90, by = 5), Inf)
age_labels <- c("<25", paste(seq(25, 85, by = 5), seq(29, 89, by = 5), sep = "-"),
                ">90")

df <- df %>% dplyr::mutate(age_bin = as.factor(cut(Age, breaks = age_breaks, labels = age_labels, right = FALSE)))

df$race_aian <- as.integer(df$raceeth == "AMERICAN INDIAN OR ALASKA NATIVE")
df$race_asian <- as.integer(df$raceeth == "ASIAN")
df$race_black <- as.integer(df$raceeth == "BLACK OR AFRICAN AMERICAN")
df$race_hispanic <- as.integer(df$raceeth == "HISPANIC" )
df$race_other <- as.integer(df$raceeth == "OTHER")
df$race_white <- as.integer(df$raceeth == "WHITE")
df$race_nonwhite <- as.integer(df$raceeth != "WHITE")

table1(~race_nonwhite+race_black+race_white+race_hispanic+race_aian+race_asian+race_other, data = df)

# TABLE 1: Sample characteristics, bandwidth only.
# Sample of 99-103 F

exhibit1_baseline_vars <- c(
  "Age", "female", "male",
  "race_nonwhite", "race_white", "race_aian", "race_asian", "race_black", "race_hispanic", "race_other",
  "comorb_sum", "days_inpatient"
)

# Exhibit 1 BOTTOM: Discontinuities per characteristic
exhibit1_label_map <- list(
  Age = "Age",
  female = "Female, %",
  male = "Male, %",
  race_nonwhite = "Non-White, %",
  race_white = "White, %",
  race_aian = "American Indian or Alaska Native, %",
  race_asian = "Asian, %",
  race_black = "Black or African American, %",
  race_hispanic = "Hispanic, %",
  race_other = "Other race not specified, %",
  comorb_sum = "Elixhauser Score",
  days_inpatient = "Number of inpatient care days, prior year"
)


# Exhibit 1 TOP: Aggregates
# Aggregate counts within bandwidth
exhibit1_agg_rows <- tibble::tibble(
  level = c("Visits", "Unique patients", "Sites", "Providers"),
  n_in_bw = c(nrow(df), n_distinct(df$PatientICN),  n_distinct(df$provider_id), n_distinct(df$site))
)

# Header counts for the requested ranges
exhibit1_agg <- df %>% mutate(
  within = if_else(TEMPERATURE >= 100.5 & TEMPERATURE <= 101.4, 1, 0), # 167,513
  below = if_else(TEMPERATURE >= 100.5 & TEMPERATURE <= 100.9, 1,0), # 100,666
  above = if_else(TEMPERATURE >= 101.0 & TEMPERATURE <= 101.4, 1,0) )#  66,847

full <- exhibit1_agg %>%
  mutate(Sample = "Full") %>%
  group_by(Sample) %>%
  dplyr::summarize(
    Visits = formatC(n(), format = "d", big.mark = ","),
    Patients = formatC(n_distinct(PatientICN), format = "d", big.mark = ","),
    Providers = formatC(n_distinct(provider_id), format = "d", big.mark = ","),
    Sites = n_distinct(site)
  )

within <- exhibit1_agg %>%
  mutate(Sample = "Within bandwidth") %>%
  filter(within == 1) %>%
  group_by(Sample) %>%
  dplyr::summarize(
    Visits = formatC(n(), format = "d", big.mark = ","),
    Patients = formatC(n_distinct(PatientICN), format = "d", big.mark = ","),
    Providers = formatC(n_distinct(provider_id), format = "d", big.mark = ","),
    Sites = n_distinct(site)
  )

below <- exhibit1_agg %>%
  mutate(Sample = "Below bandwidth") %>%
  filter(below == 1) %>%
  group_by(Sample) %>%
  dplyr::summarize(
    Visits = formatC(n(), format = "d", big.mark = ","),
    Patients = formatC(n_distinct(PatientICN), format = "d", big.mark = ","),
    Providers = formatC(n_distinct(provider_id), format = "d", big.mark = ","),
    Sites = n_distinct(site)
  )

above <- exhibit1_agg %>%
  mutate(Sample = "Above bandwidth") %>%
  filter(above == 1) %>%
  group_by(Sample) %>%
  dplyr::summarize(
    Visits = formatC(n(), format = "d", big.mark = ","),
    Patients = formatC(n_distinct(PatientICN), format = "d", big.mark = ","),
    Providers = formatC(n_distinct(provider_id), format = "d", big.mark = ","),
    Sites = n_distinct(site)
  )

exhibit1_agg <- rbind(full, within, below, above)

write.csv(exhibit1_agg, file = file.path(data_dir, "table_S1_sample_characteristics.csv"), row.names = FALSE)
openxlsx::write.xlsx(exhibit1_agg, file = file.path(output_dir, "table_S1_sample_characteristics.xlsx"), overwrite = TRUE)

# Dan's versions: build publication-ready Exhibit 1 tables

exhibit1_model_results <- run_outcome_batch(
  df = df,
  outcomes = exhibit1_baseline_vars,
  cutoff = cutoff,
  bw = bw,
  model = "TIME",
  covs_label = "sta3n_time",
  method = method
)

# Prepare results (map internal names to nicer labels)
exhibit1_model_results <- exhibit1_model_results %>% 
  dplyr::mutate(outcome = dplyr::if_else(outcome %in% names(exhibit1_label_map), unlist(exhibit1_label_map[outcome]), outcome)) %>%
  dplyr::mutate(
    total_fmt = if_else(outcome %in% c("Age", "Number of inpatient care days, prior year", "Elixhauser Score"), sprintf("%.2f (%.2f)", mean_total, sd_total),  sprintf("%.1f%%", mean_total*100)),
    within_fmt= if_else(outcome %in% c("Age", "Number of inpatient care days, prior year", "Elixhauser Score"), sprintf("%.2f (%.2f)", mean_in_bw, sd_in_bw),  sprintf("%.1f%%", mean_in_bw*100)),
    below_fmt  = if_else(outcome %in% c("Age", "Number of inpatient care days, prior year", "Elixhauser Score"), sprintf("%.2f (%.2f)", mean_below_cutoff, sd_below_cutoff),  sprintf("%.1f%%", mean_below_cutoff*100)),
    above_fmt  = if_else(outcome %in% c("Age", "Number of inpatient care days, prior year", "Elixhauser Score"), sprintf("%.2f (%.2f)", mean_at_or_above_cutoff, sd_at_or_above_cutoff),  sprintf("%.1f%%", mean_at_or_above_cutoff*100))
  )

# Age = "Age",
# female = "% Female"
# race_nonwhite = "% Non-White"
# comorb_sum = "Elixhauser Score"

# Dan's table: drop days_inpatient and drop SE and p-value
dan_table_final <- exhibit1_model_results %>%
  filter(outcome %in% c("Age", "Female, %", "Male, %", "Non-White, %", "White, %", "Elixhauser Score", "Number of inpatient care days, prior year")) %>%
  transmute(
    Characteristic = outcome,
    `Total (n=1,962,088)` = total_fmt,
    `Within bandwidth (n=167,513)` = within_fmt,
    `Below threshold (n=100,666)` = below_fmt,
    `Above threshold (n=66,847)` = above_fmt,
    `Estimate [95% C.I]` = paste0(
      ifelse(is.na(estimate), "", sprintf("%0.2f", estimate)), 
      ifelse(is.na(ci_low) | is.na(ci_high), "", paste0(" [", sprintf("%0.2f", ci_low), ", ", sprintf("%0.2f", ci_high), "]"))),
    `% Change Relative to Mean within Bandwidth` = paste0(ifelse(is.na(pct_change), "", paste0(sprintf("%0.2f%%", pct_change)))
    )
  )

# Render and save publication-ready versions

write.csv(dan_table_final, file = file.path(data_dir, "table1_balance_tests.csv"), row.names = FALSE)
openxlsx::write.xlsx(dan_table_final, file = file.path(output_dir, "table1_balance_tests.xlsx"), overwrite = TRUE)

# ft_a <- flextable::flextable(aaron_table_final)
# ft_a <- flextable::theme_vanilla(ft_a)
# ft_a <- flextable::autofit(ft_a)


# flextable::save_as_image(ft_d, path = "ppt/exhibit1_dan_table.png", height = 6, width = 8)

#####################
# Figure 1: Placebo / Balance Tests RD Panels
#####################

# ── Step 1: Run models and return data (cacheable) ──────────────────────────
run_rd_data_fig1 <- function(outcomes, labels, xlow = 100, xhigh = 102, panel_id = NULL) {
  stopifnot(length(outcomes) == length(labels))
  
  res_list <- lapply(outcomes, function(out) {
    analyze_outcome(df %>% filter(TEMPERATURE >= xlow & TEMPERATURE <= xhigh),
                    outcome = out, cutoff = cutoff, model = "TIME",
                    covs_label = "sta3n_time", method = method, h_override = bw)
  })
  
  lines_df <- purrr::imap_dfr(res_list, function(res, nm) {
    fv <- res$fitted_values
    if (is.null(fv)) return(NULL)
    fv %>% dplyr::filter(!is.na(y_fitted)) %>% dplyr::mutate(series = labels[[nm]])
  })
  
  points_df <- purrr::imap_dfr(res_list, function(res, nm) {
    rm <- res$raw_means
    if (is.null(rm)) return(NULL)
    rm %>% dplyr::mutate(series = labels[[nm]])
  })
  
  if (nrow(lines_df))  lines_df$series  <- factor(lines_df$series,  levels = labels)
  if (nrow(points_df)) points_df$series <- factor(points_df$series, levels = labels)
  
  list(lines_df = lines_df, points_df = points_df, outcomes = outcomes, labels = labels)
}

# ── Step 2: Plot from pre-computed data ─────────────────────────────────────
plot_rd_panel_fig1 <- function(panel_data, fillcolor = "grey", title = NULL,
                               ylow = 0, yhigh = 1, xlow = 100, xhigh = 102) {
  lines_df  <- panel_data$lines_df
  points_df <- panel_data$points_df
  outcomes  <- panel_data$outcomes
  labels    <- panel_data$labels
  
  shapes <- setNames(rep(c(16, 17, 15, 18, 3, 4, 8, 7), length.out = length(labels)), labels)
  
  is_pct <- any(outcomes %in% c("female", "non_white"))
  
  base_plot <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = cutoff - bw, xmax = cutoff + bw, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.35) +
    ggplot2::geom_line(data = lines_df, ggplot2::aes(x = TEMPERATURE, y = y_fitted, color = fillcolor, group = interaction(series, side)), linewidth = 1.1) +
    ggplot2::geom_point(data = points_df, ggplot2::aes(x = TEMPERATURE, y = y_raw_mean, color = fillcolor, shape = series), size = 2.1, alpha = 0.8) +
    ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed", color = "gray55") +
    ggplot2::xlim(xlow, xhigh) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    theme_science() +
    ggplot2::theme(legend.position = "none", plot.title.position = "plot", legend.box = "vertical")
  
  if (is_pct) {
    base_plot <- base_plot + scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(ylow, yhigh))
  } else {
    base_plot <- base_plot + ggplot2::ylim(ylow, yhigh)
  }
  
  base_plot
}

# ── Convenience wrapper: run model + plot in one call (backward-compatible) ─
rd_panel_exhibit2 <- function(outcomes, labels, colors = "gray55", panel_id, title = NULL,
                              fillcolor = "grey", ylow = 0, yhigh = 1, xlow = 100, xhigh = 102) {
  panel_data <- run_rd_data_fig1(outcomes, labels, xlow, xhigh, panel_id)
  plot_rd_panel_fig1(panel_data, fillcolor = fillcolor, title = title,
                     ylow = ylow, yhigh = yhigh, xlow = xlow, xhigh = xhigh)
}

# Age 25-100
#

grey_palette <- RColorBrewer::brewer.pal(4, "Greys")

ex2_panel_A <- rd_panel_exhibit2(
  outcomes = c("Age"),
  labels = c(Age = "Age"),
  fillcolor = grey_palette[[1]],
  panel_id = "Age",
  title = "Age, years",
  ylow = 40,
  yhigh = 80
)

ex2_panel_B <- rd_panel_exhibit2(
  outcomes = c("female"),
  labels = c(female = "% Female"),
  fillcolor = grey_palette[[2]],
  panel_id = "B",
  title = "Female, %",
  ylow = 0.05,
  yhigh = 0.15
)

ex2_panel_C <- rd_panel_exhibit2(
  outcomes = c("non_white"),
  labels = c(non_white = "% Non-White"),
  fillcolor = grey_palette[[3]],
  panel_id = "C",
  title = "Non-White, %",
  ylow = 0.2,
  yhigh = 0.6
)

ex2_panel_D <- rd_panel_exhibit2(
  outcomes = c("comorb_sum"),
  labels = c(comorb_sum = "Elixhauser Score"),
  fillcolor = grey_palette[[4]],
  panel_id = "D",
  title = "Elixhauser Score",
  ylow = 2,
  yhigh = 5
)

ex2_panel_E <- rd_panel_exhibit2(
  outcomes = c("days_inpatient"),
  labels = c(days_inpatient = "Days"),
  # fillcolor = grey_palette[[5]],
  panel_id = "E",
  title = "Number of inpatient care days, prior year",
  ylow = 8,
  yhigh = 16
)

blank_panel <- patchwork::plot_spacer()

#ex2_combined <- (ex2_panel_A | ex2_panel_B) / (ex2_panel_C | ex2_panel_D) 
ex2_combined_v2 <- (ex2_panel_A | ex2_panel_B | ex2_panel_C) / ( ex2_panel_D | ex2_panel_E | blank_panel)

#ex2_combined
ex2_combined_v2

#ggsave(file.path(output_dir, "fig1_placebo_tests.png"), ex2_combined, height = 8, width = 8, dpi = 300)
ggsave(file.path(output_dir, "fig1_placebo_tests_v2.png"), ex2_combined_v2, height = 8, width = 10, dpi = 300)

# Figure 2: Treatment outcomes — main four panels
# Figure 3a: Select labs, antibiotics, and medications

# ── Step 1: Run models and return data (cacheable) — uses DEMO_TIME covariates ─
run_rd_data <- function(outcomes, labels, colors, xlow = 100, xhigh = 102, panel_id = NULL) {
  stopifnot(length(outcomes) == length(labels))
  
  res_list <- lapply(outcomes, function(out) {
    analyze_outcome(df %>% filter(TEMPERATURE >= xlow & TEMPERATURE <= xhigh),
                    outcome = out, cutoff = cutoff, model = "DEMO_TIME",
                    covs_label = "sta3n_time_demo", method = method, h_override = bw)
  })
  
  outcome_levels <- unname(labels)
  
  lines_df <- purrr::imap_dfr(res_list, function(res, nm) {
    fv <- res$fitted_values
    if (is.null(fv)) return(NULL)
    fv %>%
      dplyr::filter(!is.na(y_fitted)) %>%
      dplyr::mutate(outcome = labels[[nm]], color = colors[[nm]])
  })
  
  points_df <- purrr::imap_dfr(res_list, function(res, nm) {
    rm <- res$raw_means
    if (is.null(rm)) return(NULL)
    rm %>% dplyr::mutate(outcome = labels[[nm]], color = colors[[nm]])
  })
  
  if (nrow(lines_df))  lines_df  <- lines_df  %>% dplyr::mutate(outcome = factor(outcome, levels = outcome_levels))
  if (nrow(points_df)) points_df <- points_df %>% dplyr::mutate(outcome = factor(outcome, levels = outcome_levels))
  
  list(lines_df = lines_df, points_df = points_df, outcomes = outcomes, labels = labels, colors = colors)
}

# ── Step 2: Plot from pre-computed data ─────────────────────────────────────
plot_rd_panel <- function(panel_data, title = NULL, subtitle = NULL,
                          ylow = 0, yhigh = 1, xlow = 100, xhigh = 102) {
  lines_df  <- panel_data$lines_df
  points_df <- panel_data$points_df
  outcomes  <- panel_data$outcomes
  labels    <- panel_data$labels
  
  base_plot <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = cutoff - bw, xmax = cutoff + bw, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.35) +
    ggplot2::geom_line(data = lines_df, ggplot2::aes(x = TEMPERATURE, y = y_fitted, color = color, group = interaction(outcome, side)), linewidth = 0.75) +
    ggplot2::geom_point(data = points_df, ggplot2::aes(x = TEMPERATURE, y = y_raw_mean, color = color), size = 1.5, alpha = 0.8) +
    ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed", color = "gray55") +
    ggplot2::facet_grid(rows = ggplot2::vars(outcome), scales = "free_y", space = "fixed", switch = "y") +
    ggplot2::scale_color_identity() +
    ggplot2::coord_cartesian(ylim = c(ylow, yhigh)) +
    ggplot2::xlim(xlow, xhigh) +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_science() +
    ggplot2::theme(
      legend.position = "none",
      plot.title.position = "plot",
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 0, family = "Helvetica", size = 9)
    )
  
  if (all(!outcomes %in% c("count_M", "count_R", "count_L"))) {
    base_plot <- base_plot + scale_y_continuous(labels = percent_format(accuracy = 1))
  }
  
  base_plot
}

# ── Convenience wrapper: run model + plot in one call (backward-compatible) ─
rd_panel_ex3 <- function(outcomes, labels, colors, panel_id, title = NULL, subtitle = NULL,
                         ylow = 0, yhigh = 1, xlow = 100, xhigh = 102) {
  panel_data <- run_rd_data(outcomes, labels, colors, xlow, xhigh, panel_id)
  plot_rd_panel(panel_data, title = title, subtitle = subtitle,
                ylow = ylow, yhigh = yhigh, xlow = xlow, xhigh = xhigh)
}

# ── Panel Data Caching Helpers ──────────────────────────────────────────────
# Save panel_data to CSV so you can reload and tweak visuals without re-running models.
#
# Workflow:
#   data_A  <- run_rd_data(outcomes, labels, colors)
#   save_panel_data(data_A, "fig2_panel_A")           # writes to data_dir
#   data_A  <- load_panel_data("fig2_panel_A")         # reload later
#   plot_A  <- plot_rd_panel(data_A, title = "...")     # re-plot instantly

save_panel_data <- function(panel_data, name, dir = data_dir) {
  write.csv(panel_data$lines_df,  file.path(dir, paste0(name, "_lines.csv")),  row.names = FALSE)
  write.csv(panel_data$points_df, file.path(dir, paste0(name, "_points.csv")), row.names = FALSE)
  # Save metadata (outcomes, labels, colors) as a small CSV
  meta <- data.frame(
    outcome = panel_data$outcomes,
    label   = unname(panel_data$labels),
    color   = if (!is.null(panel_data$colors)) unname(panel_data$colors) else NA_character_,
    stringsAsFactors = FALSE
  )
  write.csv(meta, file.path(dir, paste0(name, "_meta.csv")), row.names = FALSE)
  invisible(panel_data)
}

load_panel_data <- function(name, dir = data_dir) {
  lines_df  <- read.csv(file.path(dir, paste0(name, "_lines.csv")),  stringsAsFactors = FALSE)
  points_df <- read.csv(file.path(dir, paste0(name, "_points.csv")), stringsAsFactors = FALSE)
  meta      <- read.csv(file.path(dir, paste0(name, "_meta.csv")),   stringsAsFactors = FALSE)
  
  outcomes <- meta$outcome
  labels   <- setNames(meta$label, meta$outcome)
  colors   <- setNames(meta$color, meta$outcome)
  
  outcome_levels <- unname(labels)
  if ("outcome" %in% names(lines_df))  lines_df$outcome  <- factor(lines_df$outcome,  levels = outcome_levels)
  if ("outcome" %in% names(points_df)) points_df$outcome <- factor(points_df$outcome, levels = outcome_levels)
  if ("series"  %in% names(lines_df))  lines_df$series   <- factor(lines_df$series,   levels = labels)
  if ("series"  %in% names(points_df)) points_df$series  <- factor(points_df$series,  levels = labels)
  
  list(lines_df = lines_df, points_df = points_df, outcomes = outcomes, labels = labels, colors = colors)
}

# Color palettes per row for clarity
red_palette <- RColorBrewer::brewer.pal(5, "Reds")
blue_palette <- RColorBrewer::brewer.pal(6, "Blues")
green_palette <- RColorBrewer::brewer.pal(6, "Greens")

# Figure 2: Main outcomes only

ex3v2_panel_A <- rd_panel_ex3(
  outcomes = c("count_M"),
  labels = c(count_M = ""),
  colors = c(count_M = red_palette[[3]]),
  panel_id = "A",
  title = "Number of medications",
  ylow = 2,
  yhigh = 4
)

ex3v2_panel_B <- rd_panel_ex3(
  outcomes = c("count_L"),
  labels = c(count_L = ""),
  colors = c(count_L = red_palette[[4]]),
  panel_id = "B",
  title = "Number of laboratory tests",
  ylow = 5,
  yhigh = 10
)

ex3v2_panel_C <- rd_panel_ex3(
  outcomes = c("count_R"),
  labels = c(count_R = ""),
  colors = c(count_R = red_palette[[4]]),
  panel_id = "C",
  title = "Number of radiology tests",
  ylow = 0.75,
  yhigh = 1.5
)

ex3v2_panel_D_alt <- rd_panel_ex3(
  outcomes = c("admit"),
  labels = c(admit = ""),
  colors = c(admit = red_palette[[5]]),
  panel_id = "D",
  title = "Admission rate",
  ylow = 0.3,
  yhigh= 0.65
)

# ex3v2 <- (ex3v2_panel_A | ex3v2_panel_B) / (ex3v2_panel_C | ex3v2_panel_D)
ex3v2_alt <- (ex3v2_panel_A | ex3v2_panel_B) / (ex3v2_panel_C | ex3v2_panel_D_alt)

ex3v2_alt

#ggsave(file.path(output_dir, "fig2_main_outcomes_v1.png"), ex3v2, height = 7, width = 7, dpi = 300)
ggsave(file.path(output_dir, "fig2_main_outcomes_v2.png"), ex3v2_alt, height = 7, width = 7, dpi = 300)


# Figure 3a: Select labs, abx, and medications
purple_palette <- RColorBrewer::brewer.pal(6, "Purples")

ex3_panel_abx <- rd_panel_ex3(
  outcomes = c("is_any_abx"),
  labels = c(is_any_abx = ""),
  colors = c(is_any_abx = purple_palette[3]),
  panel_id = "A",
  title = "Any Antibiotic",
  ylow = 0.25,
  yhigh = 0.6
)

ex3_panel_top3 <- rd_panel_ex3(
  outcomes = c("is_top3"),
  labels = c(is_top3 = ""),
  colors = c(is_top3 = purple_palette[5]),
  panel_id = "A",
  title = "Piperacillin/tazobactam, Cefepime,\nor Vancomycin",
  ylow = 0.05,
  yhigh = 0.25
)

ex3_panel_acet <- rd_panel_ex3(
  outcomes = c("is_acetaminophen"),
  labels = c(is_acetaminophen = ""),
  colors = c(is_acetaminophen = blue_palette[3]),
  panel_id = "D",
  title = "Acetaminophen",
  ylow = 0.1,
  yhigh = 0.5
)

ex3_panel_saline <- rd_panel_ex3(
  outcomes = c("is_sodium_chloride"),
  labels = c(is_sodium_chloride = ""),
  colors = c(is_sodium_chloride = blue_palette[4]),
  panel_id = "D",
  title = "Saline",
  ylow = 0.2,
  yhigh = 0.5
)


ex3_panel_prednisone <- rd_panel_ex3(
  outcomes = c("is_prednisone"),
  labels = c(is_prednisone = ""),
  colors = c(is_prednisone = blue_palette[5]),
  panel_id = "D",
  title = "Prednisone",
  ylow = 0.01,
  yhigh = 0.05
)

ex3_panel_ondansetron <- rd_panel_ex3(
  outcomes = c("is_ondansetron"),
  labels = c(is_ondansetron = ""),
  colors = c(is_ondansetron = blue_palette[6]),
  panel_id = "D",
  title = "Ondansetron",
  ylow = 0.05,
  yhigh = 0.1
)

ex3_panel_CBC <- rd_panel_ex3(
  outcomes = c("is_CBC"),
  labels = c(is_CBC = ""),
  colors = c(is_CBC = green_palette[3]),
  panel_id = "E",
  title = "CBC",
  ylow = 0.6,
  yhigh = 0.85
)

ex3_panel_Lactate <- rd_panel_ex3(
  outcomes = c("is_Lactate"),
  labels = c(is_Lactate = ""),
  colors = c(is_Lactate = green_palette[4]),
  panel_id = "E",
  title = "Lactate",
  ylow = 0.2,
  yhigh = 0.5
)

ex3_panel_BC <- rd_panel_ex3(
  outcomes = c("is_Blood_Culture"),
  labels = c(is_Blood_Culture = ""),
  colors = c(is_Blood_Culture = green_palette[5]),
  panel_id = "F",
  title = "Blood Culture",
  ylow = 0.25,
  yhigh = 0.65
)

ex3_panel_UA <- rd_panel_ex3(
  outcomes = c("is_UA"),
  labels = c(is_UA = ""),
  colors = c(is_UA = green_palette[6]),
  panel_id = "F",
  title = "Urine Culture/Urinalysis",
  ylow = 0.25,
  yhigh = 0.65
)

divider <- ggplot() + 
  geom_vline(xintercept = 0, linewidth = 0.5) + 
  theme_void() + 
  theme(plot.margin = margin(0, 0, 0, 0))

row1 <- (ex3_panel_CBC| ex3_panel_Lactate | divider | ex3_panel_abx | divider | ex3_panel_acet| ex3_panel_saline)
row1 <- row1 + plot_layout(widths = c(1, 1, 0.05, 1, 0.05, 1, 1))

row2 <- (ex3_panel_BC | ex3_panel_UA | divider | ex3_panel_top3 | divider | ex3_panel_prednisone | ex3_panel_ondansetron)
row2 <- row2 + plot_layout(widths = c(1, 1, 0.05, 1, 0.05, 1, 1))

ex3_abx_meds_labs <- row1 / row2
ex3_abx_meds_labs

ggsave(file.path(output_dir, "fig3a_abx_meds_labs.png"), ex3_abx_meds_labs, height = 8, width = 10, dpi = 300)

######################################
# Figure 4: Health outcomes (one row)
#######################################

orange_palette <- RColorBrewer::brewer.pal(6, "Oranges")

ex4_panel_A <- rd_panel_ex3(outcomes = c("dead30"), 
                            labels = c(dead30 = ""), 
                            colors = c(dead30 = orange_palette[4]), 
                            panel_id = "A", 
                            ylow = 0,
                            yhigh = 0.05,
                            title = "Mortality, %")

ex4_panel_B <- rd_panel_ex3(outcomes = c("icu_any_30"), 
                            labels = c(icu_any_30 = ""), 
                            colors = c(icu_any_30 = orange_palette[5]), 
                            panel_id = "B", 
                            ylow = 0,
                            yhigh = 0.15,
                            title = "ICU stay, %")

ex4_panel_C <- rd_panel_ex3(outcomes = c("cdiff_30d"), 
                            labels = c(cdiff_30d = ""), 
                            colors = c(cdiff_30d = orange_palette[6]), 
                            panel_id = "C", 
                            ylow = 0,
                            yhigh = 0.03,
                            title = "C. Difficile diagnosis, %")

#ex4_combined <- (ex4_panel_A | ex4_panel_B )
ex4v2_combined <- (ex4_panel_A | ex4_panel_B | ex4_panel_C)

#ex4_combined
ex4v2_combined

ggsave(file.path(output_dir, "fig4_health_outcomes.png"), ex4v2_combined, height = 5, width = 10, dpi = 300)
#ggsave(file.path(output_dir, "fig4_health_outcomes_no_cdiff.png"), ex4_combined, height = 5, width = 7, dpi = 300)

######################################
# Figure 3b: Radiology / Imaging outcomes (CT, MRI)
#######################################

teal_palette <- RColorBrewer::brewer.pal(6, "Set2")

ex_img_panel_A <- rd_panel_ex3(outcomes = c("is_CT"),
                               labels = c(is_CT = ""),
                               colors = c(is_CT = teal_palette[1]),
                               panel_id = "A",
                               ylow = 0, yhigh = 0.5,
                               title = "CT scan, %")

ex_img_panel_B <- rd_panel_ex3(outcomes = c("is_MRI"),
                               labels = c(is_MRI = ""),
                               colors = c(is_MRI = teal_palette[2]),
                               panel_id = "B",
                               ylow = 0, yhigh = 0.05,
                               title = "MRI, %")

ex_img_panel_C <- rd_panel_ex3(outcomes = c("is_CT_MRI"),
                               labels = c(is_CT_MRI = ""),
                               colors = c(is_CT_MRI = teal_palette[3]),
                               panel_id = "C",
                               ylow = 0, yhigh = 0.5,
                               title = "CT or MRI, %")

ex_imaging_combined <- (ex_img_panel_A | ex_img_panel_B | ex_img_panel_C)
ex_imaging_combined

ggsave(file.path(output_dir, "fig3b_imaging_outcomes.png"), ex_imaging_combined,
       height = 5, width = 12.1, units = "cm", dpi = 300, scale = 2.5)

# Save imaging exhibit data
write.csv(data.frame(outcome = c("is_CT", "is_MRI", "is_CT_MRI"),
                     label = c("CT scan", "MRI", "CT or MRI")),
          file = file.path(data_dir, "exhibit_imaging_panel_info.csv"), row.names = FALSE)

#######################
# Figure 5: Forest plots (forestploter — aligned multi-outcome)
########################

# --- Reusable function: build an aligned forest plot with forestploter ---
# outcomes_list: named list like list(count_L = "Number of\nlaboratory tests", ...)
# subgroup_table: data.frame with columns Subgroup, N_label, outcome, estimate, ci_low, ci_high
# Each outcome becomes its own column-panel, all sharing the same row labels & N.
# scale_pct_outcomes: character vector of outcome names whose estimates should be multiplied by 100

build_aligned_forest <- function(subgroup_table, outcomes_list,
                                 scale_pct_outcomes = NULL,
                                 ci_col_widths = rep(1.5, length(outcomes_list)),
                                 file_path = NULL,
                                 fig_width = 18.4, fig_height = 12,
                                 title = NULL) {
  
  # Create the left-side text data: one row per subgroup, with Subgroup + N columns
  # Take the first outcome's data to get unique rows in order
  first_outcome <- names(outcomes_list)[1]
  row_data <- subgroup_table %>%
    dplyr::filter(is.na(outcome) | outcome == first_outcome) %>%
    dplyr::transmute(Subgroup,
                     `N (Below/Above)` = ifelse(!is.na(n_below), paste0(n_below, "/", n_above), ""))
  
  n_rows <- nrow(row_data)
  
  # For each outcome, extract estimate + CI and build display columns
  for (oname in names(outcomes_list)) {
    odata <- subgroup_table %>%
      dplyr::filter(is.na(outcome) | outcome == oname)
    
    est <- odata$estimate
    lo  <- odata$ci_low
    hi  <- odata$ci_high
    
    # Scale percent outcomes
    if (!is.null(scale_pct_outcomes) && oname %in% scale_pct_outcomes) {
      est <- est * 100; lo <- lo * 100; hi <- hi * 100
    }
    
    col_name <- outcomes_list[[oname]]
    # Add whitespace column for the CI plot area
    row_data[[paste0(" ", col_name)]] <- paste(rep(" ", 20), collapse = "")
    row_data[[paste0("est_", oname)]] <- est
    row_data[[paste0("lo_",  oname)]] <- lo
    row_data[[paste0("hi_",  oname)]] <- hi
  }
  
  # Build the forestploter table — add bold styling for header rows
  is_header <- is.na(row_data[[paste0("est_", first_outcome)]])
  row_data$Subgroup <- ifelse(is_header, row_data$Subgroup, paste0("   ", row_data$Subgroup))
  
  display_cols <- !grepl("^est_|^lo_|^hi_", names(row_data))
  display_data <- row_data[, display_cols]
  
  # Determine which columns are the CI-plot spacer columns
  ci_col_indices <- which(grepl("^ ", names(display_data)))
  
  # Theme for forestploter
  tm <- forest_theme(
    base_size = 7,
    #base_family = "Helvetica",
    ci_pch = 16,
    ci_col = "black",
    ci_lwd = 1,
    ci_Theight = 0.15,
    refline_col = "gray50",
    refline_lty = "dashed",
    vertline_col = "gray90",
    summary_fill = "black",
    summary_col = "black")
  
  # Build the forest plot
  p <- forest(
    data = row_data[, !grepl("^est_|^lo_|^hi_", names(row_data))],
    est  = lapply(names(outcomes_list), function(o) row_data[[paste0("est_", o)]]),
    lower = lapply(names(outcomes_list), function(o) row_data[[paste0("lo_", o)]]),
    upper = lapply(names(outcomes_list), function(o) row_data[[paste0("hi_", o)]]),
    ci_column = ci_col_indices,
    ref_line = 0,
    theme = tm
  )
  
  # Add column headers (outcome titles) — bold
  for (i in seq_along(ci_col_indices)) {
    col_i <- ci_col_indices[i]
    oname <- names(outcomes_list)[i]
    olabel <- outcomes_list[[oname]]
    p <- add_text(p, text = olabel, col = col_i, row = 0,
                  gp = gpar(fontface = "bold", fontsize = 8 # , fontfamily = "Helvetica"
                  ),
                  part = "header")
  }
  
  # Bold the header/group label rows
  for (r in which(is_header)) {
    p <- edit_plot(p, row = r, col = 1,
                   gp = gpar(fontface = "bold"))
  }
  
  if (!is.null(file_path)) {
    png(file_path, width = fig_width, height = fig_height, units = "cm", res = 300)
    print(p)
    dev.off()
  }
  
  p
}

# --- Figure 5: Main outcomes forest plot ---

ex5_outcomes <- c("count_L", "count_R", "count_M", "admit")

# Overall:
ex5_overall_model <- run_outcome_batch(df = df, outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Overall", Subgroup = "Overall", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Sex:
sex_row <- data.frame(Characteristic = "Sex", Subgroup = "Sex", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5_male_model <- run_outcome_batch(df = df %>% filter(female == 0), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Sex", Subgroup = "Male", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5_female_model <- run_outcome_batch(df = df %>% filter(female == 1), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Sex", Subgroup = "Female", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Age:
age_row <- data.frame(Characteristic = "Age", Subgroup = "Age", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5_below_65_model <- run_outcome_batch(df = df %>% filter(Age < 65), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Age", Subgroup = "Below 65", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5_above_65_model <- run_outcome_batch(df = df %>% filter(Age >= 65), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Age", Subgroup = "65 and above", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Race/Ethnicity:
race_row <- data.frame(Characteristic = "Race/Ethnicity", Subgroup = "Race/Ethnicity", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5_race_white_model <- run_outcome_batch(df = df %>% filter(raceeth == "WHITE"), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Race/Ethnicity", Subgroup = "White", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5_race_nonwhite_model <- run_outcome_batch(df = df %>% filter(raceeth != "WHITE"), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Race/Ethnicity", Subgroup = "Non-White", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Elixhauser Score:
elix_row <- data.frame(Characteristic = "Elixhauser Score", Subgroup = "Elixhauser Score", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5_below_3_model <- run_outcome_batch(df = df %>% filter(comorb_sum < 3), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Elixhauser Score", Subgroup = "Fewer than 3", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5_above_3_model <- run_outcome_batch(df = df %>% filter(comorb_sum >= 3), outcomes = ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Elixhauser Score", Subgroup = "3 or more", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Combine into exhibit 5 table:
ex5_table <- rbind(ex5_overall_model,
                   sex_row, ex5_male_model, ex5_female_model,
                   age_row, ex5_below_65_model, ex5_above_65_model,
                   race_row, ex5_race_white_model, ex5_race_nonwhite_model,
                   elix_row, ex5_below_3_model, ex5_above_3_model)

# Save underlying data as CSV
write.csv(ex5_table, file = file.path(data_dir, "fig5_forest_data.csv"), row.names = FALSE)

# Build aligned forest plot — main outcomes (labs -> radiology -> meds -> admission)
ex5_main_forest <- build_aligned_forest(
  subgroup_table = ex5_table,
  outcomes_list = list(
    count_L = "Number of\nlaboratory tests",
    count_R = "Number of\nradiology tests",
    count_M = "Number of\nmedications",
    admit   = "Admission\nrate"
  ),
  file_path = file.path(output_dir, "fig5_forest_main_outcomes.png"),
  fig_width = 18.4, fig_height = 10
)

# --- Figure 5b: Health outcomes forest plot ---

ex5_health_outcomes <- c("dead30", "icu_any_30", "cdiff_30d")

# Overall:
ex5h_overall <- run_outcome_batch(df = df, outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Overall", Subgroup = "Overall", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Sex:
ex5h_sex_row <- data.frame(Characteristic = "Sex", Subgroup = "Sex", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5h_male <- run_outcome_batch(df = df %>% filter(female == 0), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Sex", Subgroup = "Male", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5h_female <- run_outcome_batch(df = df %>% filter(female == 1), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Sex", Subgroup = "Female", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Age:
ex5h_age_row <- data.frame(Characteristic = "Age", Subgroup = "Age", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5h_below65 <- run_outcome_batch(df = df %>% filter(Age < 65), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Age", Subgroup = "Below 65", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5h_above65 <- run_outcome_batch(df = df %>% filter(Age >= 65), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Age", Subgroup = "65 and above", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Race/Ethnicity:
ex5h_race_row <- data.frame(Characteristic = "Race/Ethnicity", Subgroup = "Race/Ethnicity", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5h_white <- run_outcome_batch(df = df %>% filter(raceeth == "WHITE"), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Race/Ethnicity", Subgroup = "White", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5h_nonwhite <- run_outcome_batch(df = df %>% filter(raceeth != "WHITE"), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Race/Ethnicity", Subgroup = "Non-White", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Elixhauser Score:
ex5h_elix_row <- data.frame(Characteristic = "Elixhauser Score", Subgroup = "Elixhauser Score", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)
ex5h_below3 <- run_outcome_batch(df = df %>% filter(comorb_sum < 3), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Elixhauser Score", Subgroup = "Fewer than 3", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)
ex5h_above3 <- run_outcome_batch(df = df %>% filter(comorb_sum >= 3), outcomes = ex5_health_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Elixhauser Score", Subgroup = "3 or more", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

# Combine health outcomes forest data:
ex5h_table <- rbind(ex5h_overall,
                    ex5h_sex_row, ex5h_male, ex5h_female,
                    ex5h_age_row, ex5h_below65, ex5h_above65,
                    ex5h_race_row, ex5h_white, ex5h_nonwhite,
                    ex5h_elix_row, ex5h_below3, ex5h_above3)

write.csv(ex5h_table, file = file.path(data_dir, "fig5b_health_forest_data.csv"), row.names = FALSE)

# Build aligned health outcomes forest plot
ex5_health_forest <- build_aligned_forest(
  subgroup_table = ex5h_table,
  outcomes_list = list(
    dead30     = "Mortality, %",
    icu_any_30 = "ICU stay, %",
    cdiff_30d  = "C. difficile\ndiagnosis, %"
  ),
  file_path = file.path(output_dir, "fig5b_forest_health_outcomes.png"),
  fig_width = 18.4, fig_height = 10
)

## SUPPLEMENTARY MATERIALS:


# --- Table S1: Sample Characteristics and Temperature Distribution ---

hist_data <- df %>%
  dplyr::filter(!is.na(TEMPERATURE) & TEMPERATURE >= 100 & TEMPERATURE <= 102) %>%
  dplyr::count(temp_bin = round(TEMPERATURE, 1)) %>%
  dplyr::arrange(temp_bin)

write.csv(hist_data, file = file.path(data_dir, "appendix1_histogram_data.csv"), row.names = FALSE)

p_hist <- ggplot2::ggplot(hist_data, ggplot2::aes(x = temp_bin, y = n)) +
  ggplot2::annotate("rect",
                    xmin = cutoff - bw, xmax = cutoff + bw,
                    ymin = -Inf, ymax = Inf,
                    fill = "lightblue", alpha = 0.3) +
  ggplot2::geom_col(fill = "steelblue", alpha = 0.8) +
  ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed", color = red_palette[[2]], linewidth = 1) +
  ggplot2::labs(
    title = "Distribution of visits by temperature reading",
    subtitle = sprintf("%.1f\u2013%.1f\u00b0F, threshold: %.0f\u00b0F",
                       cutoff - bw, cutoff + bw, cutoff),
    x = "Temperature (\u00b0F)",
    y = "Number of visits"
  ) +
  theme_science(base_size = 9)

ggsave(file.path(output_dir, "fig_S1_histogram.png"), p_hist,
       height = 5, width = 10, dpi = 300)


label_map_defaults <- list(
  # Labs
  count_L = "Number of laboratory tests",
  is_CBC = "CBC, %",
  is_Lactate = "Lactate, %",
  is_Blood_Culture = "Blood culture, %",
  is_UA = "Urine test/urinalysis, %",
  # Radiology
  count_R = "Number of radiology tests",
  is_CT = "CT scan, %",
  is_MRI = "MRI, %",
  is_CT_MRI = "CT or MRI, %",
  # Medications
  count_M = "Number of medications",
  is_any_abx = "Any antibiotic, %",
  is_top3 = "Piperacillin/tazobactam, cefepime, or vancomycin, %",
  is_acetaminophen = "Acetaminophen, %",
  is_sodium_chloride = "Saline, %",
  is_prednisone = "Prednisone, %",
  is_ondansetron = "Ondansetron, %",
  # Admission
  admit = "Admission rate, %",
  # Health outcomes
  dead30 = "Mortality, %",
  icu_any_30 = "ICU stay, %",
  cdiff_30d = "C. difficile diagnosis, %"
)


# Table S2: Full treatment and health outcomes RD table:

# Ordered: labs -> radiology -> meds (antibiotics first) -> admission
outcomes_app_ex2 = c(# Labs
  "count_L",
  "is_CBC", 
  "is_Lactate", 
  "is_Blood_Culture", 
  "is_UA",
  # Radiology
  "count_R",
  "is_CT",
  "is_MRI",
  "is_CT_MRI",
  # Medications (antibiotics first)
  "count_M",
  "is_any_abx", 
  "is_top3", 
  "is_acetaminophen",
  "is_sodium_chloride", 
  "is_prednisone",
  "is_ondansetron", 
  # Admission
  "admit")


df <- df %>% 
  mutate(admit = admit * 100,
         cdiff_30d = cdiff_30d * 100,
         is_any_abx = is_any_abx * 100,
         is_top3 = is_top3 * 100,
         is_sodium_chloride = is_sodium_chloride * 100,
         is_acetaminophen = is_acetaminophen * 100,
         is_ondansetron = is_ondansetron * 100,
         is_prednisone = is_prednisone * 100,
         is_Blood_Culture = is_Blood_Culture * 100,
         is_CBC = is_CBC * 100,
         is_Lactate = is_Lactate * 100,
         is_UA = is_UA * 100,
         is_MRI = is_MRI * 100,
         is_CT = is_CT * 100,
         is_CT_MRI = is_CT_MRI * 100,
         dead30 = dead30 * 100,
         icu_any_30 = icu_any_30 * 100)

# Sta3n + time + demo (main specification)
results_app_ex2 <- run_outcome_batch(
  df = df,
  outcomes = outcomes_app_ex2,
  cutoff = cutoff,
  bw = bw,
  model = "DEMO_TIME",
  covs_label = "sta3n_time_demo",
  method = method
)

app_ex2 <- results_app_ex2 %>% 
  mutate(outcome_label = ifelse(outcome %in% names(label_map_defaults), unlist(label_map_defaults[outcome]), outcome),
         est_ci = sprintf("%.2f (%.2f, %.2f)", estimate, ci_low, ci_high)) %>%
  transmute(Outcome = outcome_label, 
            `Mean in Bandwidth(n=167,513)` = sprintf("%.2f", mean_in_bw), 
            `Mean Below Threshold (n=100,666)` = sprintf("%.2f", mean_below_cutoff), 
            `Mean Above Threshold (n=66,847)` = sprintf("%.2f", mean_at_or_above_cutoff), 
            `Estimate (95% C.I.)` = est_ci,
            `% Change Relative to Mean within Bandwidth` = sprintf("%.2f", pct_change)
  )

# Also run health outcomes through the same table format
outcomes_app_ex2_health <- c("dead30", "icu_any_30", "cdiff_30d")

results_app_ex2_health <- run_outcome_batch(
  df = df,
  outcomes = outcomes_app_ex2_health,
  cutoff = cutoff,
  bw = bw,
  model = "DEMO_TIME",
  covs_label = "sta3n_time_demo",
  method = method
)

app_ex2_health <- results_app_ex2_health %>%
  mutate(outcome_label = ifelse(outcome %in% names(label_map_defaults), unlist(label_map_defaults[outcome]), outcome),
         est_ci = sprintf("%.2f (%.2f, %.2f)", estimate, ci_low, ci_high)) %>%
  transmute(Outcome = outcome_label,
            `Mean in Bandwidth(n=167,513)` = sprintf("%.2f", mean_in_bw),
            `Mean Below Threshold (n=100,666)` = sprintf("%.2f", mean_below_cutoff),
            `Mean Above Threshold (n=66,847)` = sprintf("%.2f", mean_at_or_above_cutoff),
            `Estimate (95% C.I.)` = est_ci,
            `% Change Relative to Mean within Bandwidth` = sprintf("%.2f", pct_change))

# Combine treatment + health outcomes into one table
app_ex2_combined <- dplyr::bind_rows(app_ex2, app_ex2_health)

write.csv(app_ex2_combined, file = file.path(data_dir, "table_S2_all_outcomes.csv"), row.names = FALSE)
xlsx::write.xlsx(app_ex2_combined, file = file.path(output_dir, "table_S2_all_outcomes.xlsx"))

# Table S3: Covariate adjustment sensitivity analyses — ALL outcomes

outcomes_app_ex3 <- c(# Labs
  "count_L", "is_CBC", "is_Lactate", "is_Blood_Culture", "is_UA",
  # Radiology
  "count_R", "is_CT", "is_MRI", "is_CT_MRI",
  # Medications (antibiotics first)
  "count_M", "is_any_abx", "is_top3",
  "is_acetaminophen", "is_sodium_chloride", "is_prednisone", "is_ondansetron",
  # Admission
  "admit",
  # Health outcomes
  "dead30", "icu_any_30", "cdiff_30d")

# Three specifications

# 1. Null: no covariates
results_null_app_ex3 <- run_outcome_batch(
  df = df,
  outcomes = outcomes_app_ex3,
  cutoff = cutoff,
  model = "NULL",
  bw = bw,
  covs_label = "null",
  method = method
)

# 2. Sta3n + time
results_time_app_ex3 <- run_outcome_batch(
  df = df,
  outcomes = outcomes_app_ex3,
  cutoff = cutoff,
  bw = bw,
  model = "TIME",
  covs_label = "sta3n_time",
  method = method
)

# 3. Sta3n + time + demographics
results_demo_app_ex3 <- run_outcome_batch(
  df = df,
  outcomes = outcomes_app_ex3,
  cutoff = cutoff,
  bw = bw,
  model = "DEMO_TIME",
  covs_label = "sta3n_time_demo",
  method = method
)

# Combine results for Appendix Exhibit 3:
results_app_ex3 <- dplyr::bind_rows(results_null_app_ex3, results_time_app_ex3, results_demo_app_ex3)

# Create comparison table — outcomes ordered consistently
app_ex3 <- results_app_ex3 %>%
  dplyr::mutate(
    outcome_label = ifelse(outcome %in% names(label_map_defaults),
                           unlist(label_map_defaults[outcome]),
                           outcome),
    est_ci = sprintf("%.2f (%.2f, %.2f)", estimate, ci_low, ci_high),
    outcome = factor(outcome, levels = outcomes_app_ex3)
  ) %>%
  dplyr::arrange(outcome) %>%
  dplyr::select(Outcome = outcome_label, Specification = covs, `Estimate (95% C.I.)` = est_ci) %>%
  tidyr::pivot_wider(names_from = Specification, values_from = `Estimate (95% C.I.)`)

write.csv(app_ex3, file = file.path(data_dir, "table_S3_covariate_sensitivity.csv"), row.names = FALSE)
xlsx::write.xlsx(app_ex3, file = file.path(output_dir, "table_S3_covariate_sensitivity.xlsx"))

#####################################################################
# Figure S2: Bandwidth Sensitivity — all outcomes
# For each outcome, run the main specification at bandwidths
# 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 and plot
# RD coefficient ± 95% CI (dot-and-whisker style).
#####################################################################

bw_sensitivity_outcomes <- c(
  # Labs
  "count_L", "is_CBC", "is_Lactate", "is_Blood_Culture", "is_UA",
  # Radiology
  "count_R", # "is_CT", "is_MRI", "is_CT_MRI",
  # Medications (antibiotics first)
  "count_M", "is_any_abx", "is_top3",
  "is_acetaminophen", "is_sodium_chloride", "is_prednisone", "is_ondansetron",
  # Admission
  "admit",
  # Health outcomes
  "dead30", "icu_any_30", "cdiff_30d"
)

bw_grid <- c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)

# Run models across all bandwidths × all outcomes
bw_sensitivity_results <- purrr::map_dfr(bw_grid, function(b) {
  run_outcome_batch(
    df = df,
    outcomes = bw_sensitivity_outcomes,
    cutoff = cutoff,
    bw = b,
    model = "DEMO_TIME",
    covs_label = "sta3n_time_demo",
    method = method
  ) %>%
    dplyr::mutate(bandwidth = b)
})

# Map labels
bw_sensitivity_results <- bw_sensitivity_results %>%
  dplyr::mutate(
    outcome_label = ifelse(outcome %in% names(label_map_defaults),
                           unlist(label_map_defaults[outcome]),
                           outcome),
    outcome = factor(outcome, levels = bw_sensitivity_outcomes)
  )

# Save underlying data
write.csv(bw_sensitivity_results, file = file.path(data_dir, "fig_S2_bandwidth_sensitivity.csv"), row.names = FALSE)

plot_sensitivity <- bw_sensitivity_results %>% 
  filter(outcome %in% c("count_L", "count_R", "count_M", "admit", "is_acetaminophen", "is_sodium_chloride", "is_top3", "is_UA", "is_Blood_Culture", "icu_any_30"))

bw_sensitivity_results <- bw_sensitivity_results %>% mutate(
  outcome_label_ordered = factor(outcome_label, levels = c(
    "Number of laboratory tests", 
    "Number of radiology tests",
    "Number of medications",
    "Admission rate, %",
    "CBC, %", 
    "Lactate, %", 
    "Blood culture, %",
    "Urine test/urinalysis, %",
    "CT scan, %",
    "MRI, %",
    "CT or MRI, %",
    "Any antibiotic, %",
    "Piperacillin/tazobactam, cefepime, or vancomycin, %",
    "Acetaminophen, %",
    "Saline, %",
    "Prednisone, %",
    "Ondansetron, %",
    "Mortality, %",
    "ICU stay, %",
    "C. difficile diagnosis, %"
  )
  )
)

# --- Plot: one facet per outcome, x = bandwidth, y = RD coefficient ± 95% CI ---
p_bw_sensitivity <- ggplot2::ggplot(bw_sensitivity_results,
                                    ggplot2::aes(x = bandwidth, y = estimate)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "solid", colour = "grey40", linewidth = 0.4) +
  ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                         width = 0.03, colour = "grey50", linewidth = 0.4) +
  ggplot2::geom_point(colour = "#3182bd", size = 1.8) +
  ggplot2::facet_wrap(~outcome_label_ordered, scales = "free_y", ncol = 4) +
  ggplot2::scale_x_continuous(breaks = bw_grid,
                              labels = as.character(bw_grid)) +
  ggplot2::labs(x = "RD bandwidth (\u00B0F)",
                y = "RD coefficient (95% CI)") +
  theme_science(base_size = 7) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", size = 7),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(size = 6)
  )

p_bw_sensitivity

ggsave(file.path(output_dir, "fig_S2_bandwidth_sensitivity.png"), p_bw_sensitivity,
       width = 28, height = 22, units = "cm", dpi = 300)

# Figure S3: VISN-Level Subgroup Forest Plot (forestploter) ---

app_ex5_outcomes <- c("count_L", "count_R", "count_M", "admit")


# --- TASK 3: Sta3n to VISN Crosswalk and VISN-specific Analysis ---

# Create Sta3n to VISN mapping

visnPre2015 <- tbl(con_cdw, in_schema('Dim', 'Sta3n')) %>%
  transmute(site = Sta3n,
            VISN = VISNPreFY15,
            visn_date = "2011-01-01") %>%
  distinct() %>%
  collect()

visn2016 <- tbl(con_cdw, in_schema('Dim', 'Sta3n')) %>%
  transmute(site = Sta3n,
            VISN = VISNFY16,
            visn_date = "2015-10-01") %>%
  distinct() %>%
  collect()

visn2017 <- tbl(con_cdw, in_schema('Dim', 'Sta3n')) %>%
  transmute(site = Sta3n,
            VISN = VISNFY17,
            visn_date = "2016-10-01") %>%
  distinct() %>%
  collect()

sta3n_visn_xw <- rbind.data.frame(visnPre2015, visn2016, visn2017) %>%
  mutate(visn_date = ymd(visn_date))

setDT(sta3n_visn_xw)
setDT(analysis_ds)

sta3n_visn_xw[, site := as.character(site)]
analysis_ds[, site := as.character(site)]

setkey(sta3n_visn_xw, site, visn_date)
setkey(analysis_ds, site)

cutoff <- 101
bw <- 0.56

# Fast join:
df_visn <- sta3n_visn_xw[analysis_ds, on = "site", allow.cartesian = TRUE][
  PatientArrivalDateTime >= visn_date
][
  order(visn_date), .SD[1], by = EDISLogSID
]

age_breaks <- c(-Inf, 25, seq(30, 90, by = 5), Inf)
age_labels <- c("<25", paste(seq(25, 85, by = 5), seq(29, 89, by = 5), sep = "-"),
                ">90")

df_visn <- df_visn %>%
  dplyr::mutate(age_bin = as.factor(cut(Age, breaks = age_breaks, labels = age_labels, right = FALSE)))

df_visn <- df_visn %>% as.data.frame()
df_visn$site <- as.factor(df_visn$site)
df_visn <- df_visn %>% mutate(admit = admit * 100)

# --- Run VISN-level models using a loop instead of repetitive code ---

# Overall:
app_ex5_overall <- run_outcome_batch(df = df_visn, outcomes = app_ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
  transmute(Characteristic = "Overall", Subgroup = "Overall", outcome,
            n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
            n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
            estimate, ci_low, ci_high, p_value)

visn_row <- data.frame(Characteristic = "VISN", Subgroup = "VISN", outcome = NA, n_below = NA, n_above = NA, estimate = NA, ci_low = NA, ci_high = NA, p_value = NA, stringsAsFactors = FALSE)

# Loop over all VISNs
visn_ids <- c(1:12, 15:23)
app_ex5_visn_list <- lapply(visn_ids, function(v) {
  run_outcome_batch(df = df_visn %>% filter(VISN == v), outcomes = app_ex5_outcomes, cutoff = cutoff, bw = bw, model = "DEMO_TIME", covs_label = "sta3n_time_demo", method = method) %>%
    transmute(Characteristic = "VISN", Subgroup = as.character(v), outcome,
              n_below = formatC(n_below_cutoff, format = "d", big.mark = ","),
              n_above = formatC(n_at_or_above_cutoff, format = "d", big.mark = ","),
              estimate, ci_low, ci_high, p_value)
})

app_ex5_table <- dplyr::bind_rows(app_ex5_overall, visn_row, dplyr::bind_rows(app_ex5_visn_list))

# Save underlying data
write.csv(app_ex5_table, file = file.path(data_dir, "fig_S3_visn_forest_data.csv"), row.names = FALSE)

# Build aligned VISN-level forest plot (labs -> radiology -> meds -> admission)
app_ex5_forest <- build_aligned_forest(
  subgroup_table = app_ex5_table,
  outcomes_list = list(
    count_L = "Number of laboratory tests",
    count_R = "Number of radiology tests",
    count_M = "Number of medications",
    admit   = "Admissionn rate"
  ),
  file_path = file.path(output_dir, "fig_S3_visn_forest.png"),
  fig_width = 42, fig_height = 18
)

#####################
# Raw vs. Adjusted Overlay Comparison
#####################

comp_outcomes <- list(
  count_L  = "Laboratory tests",
  count_R  = "Radiology tests",
  count_M  = "Medications",
  admit    = "Admission rate",
  dead30   = "30-day mortality",
  icu_any_30 = "ICU admission (30d)"
)

# Palette: raw = steel blue, adjusted = coral
comp_colors <- c(raw = "#2166AC", adjusted = "#D6604D")
comp_fills  <- c(raw = "#2166AC", adjusted = "#D6604D")

# Run all outcomes with both modes
comp_res <- lapply(names(comp_outcomes), function(out) {
  analyze_outcome(
    dat        = df,
    outcome    = out,
    cutoff     = cutoff,
    model      = "DEMO_TIME",
    covs_label = "sta3n_time_demo",
    method     = method,
    h_override = bw,
    plot_mode  = c("raw", "adjusted")
  )
})
names(comp_res) <- names(comp_outcomes)

# Build one panel per outcome
make_comp_panel <- function(res, outcome_label) {
  fv <- res$fitted_values
  if (is.null(fv) || nrow(fv) == 0) return(ggplot2::ggplot() + ggplot2::labs(title = outcome_label))
  
  fv$plot_mode <- factor(fv$plot_mode, levels = c("raw", "adjusted"))
  
  # Lines use y_fitted; dots use y_observed (both stored per mode in fitted_values_df)
  lines_df  <- fv %>% dplyr::filter(!is.na(y_fitted))
  points_df <- fv %>% dplyr::filter(!is.na(y_observed)) %>%
    dplyr::distinct(TEMPERATURE, plot_mode, .keep_all = TRUE)
  
  ggplot2::ggplot() +
    ggplot2::annotate("rect",
                      xmin = cutoff - bw, xmax = cutoff + bw,
                      ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.35) +
    ggplot2::geom_line(
      data = lines_df,
      ggplot2::aes(x = TEMPERATURE, y = y_fitted,
                   color = plot_mode,
                   group = interaction(plot_mode, side)),
      linewidth = 1.0) +
    ggplot2::geom_point(
      data = points_df,
      ggplot2::aes(x = TEMPERATURE, y = y_observed,
                   color = plot_mode, shape = plot_mode),
      size = 2.0, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed", color = "gray55") +
    ggplot2::scale_color_manual(
      values = comp_colors,
      labels = c(raw = "Raw", adjusted = "Covariate-adjusted"),
      name   = NULL) +
    ggplot2::scale_shape_manual(
      values = c(raw = 16, adjusted = 17),
      labels = c(raw = "Raw", adjusted = "Covariate-adjusted"),
      name   = NULL) +
    ggplot2::xlim(100, 102) +
    ggplot2::labs(title = outcome_label, x = "Temperature (°F)", y = NULL) +
    theme_science() +
    ggplot2::theme(legend.position = "bottom")
}

comp_panels <- mapply(make_comp_panel,
                      res           = comp_res,
                      outcome_label = comp_outcomes,
                      SIMPLIFY      = FALSE)

# Arrange 2-column grid, shared legend via patchwork
comp_plot <- patchwork::wrap_plots(comp_panels, ncol = 2) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

comp_plot

# Save
ggplot2::ggsave(
  filename = file.path(output_dir, "fig_raw_vs_adjusted_comparison.png"),
  plot     = comp_plot,
  width    = 9, height = 7,
)


#####################
# Raw vs. Anchored
#####################

comp_outcomes <- list(
  count_L  = "Laboratory tests",
  count_R  = "Radiology tests",
  count_M  = "Medications",
  admit    = "Admission rate",
  dead30   = "30-day mortality",
  icu_any_30 = "ICU admission (30d)"
)

# Palette: raw = steel blue, adjusted = coral
comp_colors1 <- c(raw = "#2166AC", anchored = "#E650ED")
comp_fills1  <- c(raw = "#2166AC", anchored = "#E650ED")

# Run all outcomes with both modes
comp_res1 <- lapply(names(comp_outcomes), function(out) {
  analyze_outcome(
    dat        = df,
    outcome    = out,
    cutoff     = cutoff,
    model      = "DEMO_TIME",
    covs_label = "sta3n_time_demo",
    method     = method,
    h_override = bw,
    plot_mode  = c("raw","anchored")
  )
})
names(comp_res1) <- names(comp_outcomes)

# Build one panel per outcome
make_comp_panel1 <- function(res, outcome_label) {
  fv <- res$fitted_values
  if (is.null(fv) || nrow(fv) == 0) return(ggplot2::ggplot() + ggplot2::labs(title = outcome_label))
  
  fv$plot_mode <- factor(fv$plot_mode, levels = c("raw", "anchored"))
  
  # Lines use y_fitted; dots use y_observed (both stored per mode in fitted_values_df)
  lines_df  <- fv %>% dplyr::filter(!is.na(y_fitted))
  points_df <- fv %>% dplyr::filter(!is.na(y_observed)) %>%
    dplyr::distinct(TEMPERATURE, plot_mode, .keep_all = TRUE)
  
  ggplot2::ggplot() +
    ggplot2::annotate("rect",
                      xmin = cutoff - bw, xmax = cutoff + bw,
                      ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.35) +
    ggplot2::geom_line(
      data = lines_df,
      ggplot2::aes(x = TEMPERATURE, y = y_fitted,
                   color = plot_mode,
                   group = interaction(plot_mode, side)),
      linewidth = 1.0, alpha = 0.7) +
    ggplot2::geom_point(
      data = points_df,
      ggplot2::aes(x = TEMPERATURE, y = y_observed,
                   color = plot_mode, shape = plot_mode),
      size = 2.0, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed", color = "gray55") +
    ggplot2::scale_color_manual(
      values = comp_colors,
      labels = c(raw = "Raw", anchored = "Anchored (raw dots, shifted line)"),
      name   = NULL) +
    ggplot2::scale_shape_manual(
      values = c(raw = 16, anchored = 15),
      labels = c(raw = "Raw", anchored = "Anchored (raw dots, shifted line)"),
      name   = NULL) +
    ggplot2::xlim(100, 102) +
    ggplot2::labs(title = outcome_label, x = "Temperature (°F)", y = NULL) +
    theme_science() +
    ggplot2::theme(legend.position = "bottom")
}

comp_panels1 <- mapply(make_comp_panel1,
                       res           = comp_res,
                       outcome_label = comp_outcomes,
                       SIMPLIFY      = FALSE)

# Arrange 2-column grid, shared legend via patchwork
comp_plot1 <- patchwork::wrap_plots(comp_panels1, ncol = 2) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

comp_plot1

# Save
ggplot2::ggsave(
  filename = file.path(output_dir, "fig_raw_vs_anchored.png"),
  plot     = comp_plot1,
  width    = 9, height = 7, 
)








