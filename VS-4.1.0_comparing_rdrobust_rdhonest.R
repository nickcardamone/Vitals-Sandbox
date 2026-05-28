
## Vitals Sandbox
## Create publication exhibits and appendices
## Nick Cardamone
## Created date: 1/20/2026
## Last updated: 3/12/2026

# --- Load Libraries ---
suppressPackageStartupMessages({
  library(dplyr)
  library(rdrobust)
  library(RDHonest)
  library(sandwich)
  library(lmtest)
  #library(VINCI)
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
#con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
#con_cdw <- VINCI_DB(database = 'CDWWork')
#cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))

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

med_outcomes <- open_dataset("VS-3 Publication Analyses/working/med_outcomes_march13.parquet") %>% collect()

# Select lab outcomes:

lab_outcomes <- open_dataset("VS-3 Publication Analyses/working/lab_outcomes_march13.parquet") %>% collect()

# Select C.diff diagnosis outcomes:
# Need to change this so its dx diff 30.
cdiff_dx <- open_dataset("parquet/cdiff_analysis.parquet") %>% 
  select(EDISLogSID, cdiff_30d) %>% 
  collect()

# Select radiology imaging outcomes:
rads_outcomes <- open_dataset("VS-3 Publication Analyses/working/rads_outcomes.parquet") %>% collect()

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
#analysis_ds <- analysis_ds %>% 
#  left_join(cw_sid %>% select(PatientICN, PatientSID) %>% distinct() %>% collect(), by = "PatientSID")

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



# ══════════════════════════════════════════════════════════════════════════════
# Figure: RDRobust vs. RDHonest — 4 Bandwidth Conditions
# Layout per file: (rdrobust row) / (RDHonest row), 4 outcomes as columns
# Files: fig_rd_optimal.png, fig_rd_h04.png, fig_rd_h05.png, fig_rd_h06.png
# Estimator improvements vs. existing code:
#   - rdrobust: triangular kernel (was uniform); no hardcoded h for optimal run
#   - RDHonest: honest CIs for coarsened (0.1°F) running variable;
#               DEMO_TIME covariates via pre-residualization
#   - Dots: binned means sized by N, N >= 3 filter
#   - Lines: anchored so visual gap at cutoff == covariate-adjusted estimate
# ══════════════════════════════════════════════════════════════════════════════

# ── Configuration ──────────────────────────────────────────────────────────────

rd_fig_outcomes <- c("count_L", "count_R", "count_M", "admit")
rd_fig_labels   <- c("Lab Tests (N)", "Radiology Orders (N)",
                     "Medications Dispensed (N)", "Hospital Admission (Pr)")
rd_fig_yfmts    <- c("comma", "comma", "comma", "percent")   # admit is 0/1

rd_fig_cutoff <- 101

# NULL triggers MSE-optimal bandwidth selection in each estimator
rd_fig_bw_grid <- list(optimal = NULL, h0.4 = 0.4, h0.5 = 0.5, h0.6 = 0.6)
rd_fig_bw_labs <- c("MSE-Optimal Bandwidth", "h = 0.4\u00b0F",
                    "h = 0.5\u00b0F",        "h = 0.6\u00b0F")
rd_fig_fnames  <- c("fig_rd_optimal", "fig_rd_h04", "fig_rd_h05", "fig_rd_h06")

# DEMO_TIME covariate columns (matches analyze_outcome DEMO_TIME spec)
rd_fig_cov_cols <- c("site", "hour", "weekday", "month", "year",
                     "age_bin", "comorb_sum", "raceeth", "female")

# ── Helper: numeric covariate matrix for rdrobust ──────────────────────────────
# Replicates the DEMO_TIME cbind used in analyze_outcome()
rd_fig_make_covs <- function(d) {
  cbind(d$site, d$hour, d$weekday, d$month, d$year,
        d$age_bin, d$comorb_sum, d$raceeth, d$female)
}

# ── Helper: residualize outcome on DEMO_TIME covariates ───────────────────────
# Returns y_adj = OLS residuals + mean(y). lm() dummy-encodes factors automatically.
# Uses full-dataset OLS so covariate effects are estimated with maximum precision.
rd_fig_residualize <- function(d, outcome_col, cov_cols) {
  avail <- intersect(cov_cols, names(d))
  f     <- as.formula(paste(paste0("`", outcome_col, "`"), "~",
                            paste(avail, collapse = " + ")))
  fit   <- tryCatch(lm(f, data = d, na.action = na.exclude), error = function(e) NULL)
  if (is.null(fit)) return(d[[outcome_col]])
  residuals(fit) + mean(d[[outcome_col]], na.rm = TRUE)
}

# ── Estimator 1: rdrobust ──────────────────────────────────────────────────────
# triangular kernel (literature recommendation); h=NULL → MSE-optimal
rd_fig_run_robust <- function(d, outcome, cutoff, h = NULL) {
  y    <- d[[outcome]]
  x    <- d$TEMPERATURE
  covs <- rd_fig_make_covs(d)
  h_arg <- if (is.null(h)) NULL else c(h, h)
  fit <- tryCatch(
    rdrobust::rdrobust(y = y, x = x, c = cutoff,
                       covs = covs, h = h_arg,
                       p = 1, kernel = "triangular",
                       masspoints = "adjust", vce = "hc1"),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  list(
    estimate = as.numeric(fit$coef[1]),
    ci_low   = as.numeric(fit$ci[1, 1]),
    ci_high  = as.numeric(fit$ci[1, 2]),
    bw_used  = as.numeric(fit$bws["h", "left"])
  )
}

# ── Estimator 2: RDHonest ──────────────────────────────────────────────────────
# Honest CIs correct for coarsening/discreteness (Kolesár & Rothe 2018 AER).
# Covariates via pre-residualization; h=NULL → MSE-optimal via RDHonest.
rd_fig_run_honest <- function(d, outcome, cutoff, cov_cols, h = NULL) {
  d$.y_adj <- rd_fig_residualize(d, outcome, cov_cols)
  fit <- tryCatch({
    if (is.null(h)) {
      RDHonest::RDHonest(.y_adj ~ TEMPERATURE, data = d,
                         cutoff = cutoff, kern = "triangular",
                         opt.criterion = "MSE", se.method = "nn")
    } else {
      RDHonest::RDHonest(.y_adj ~ TEMPERATURE, data = d,
                         cutoff = cutoff, kern = "triangular",
                         h = h, se.method = "nn")
    }
  }, error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  # Defensive extraction — handles both tbl_df and named-list output structures
  cf <- fit$coefficients
  get_cf <- function(nm) {
    if (is.data.frame(cf) && nm %in% names(cf)) return(as.numeric(cf[[nm]][1]))
    if (!is.null(cf[[nm]]))                      return(as.numeric(cf[[nm]][1]))
    NA_real_
  }
  bw_val <- if (is.null(h)) get_cf("bandwidth") else h
  list(
    estimate = get_cf("estimate"),
    ci_low   = get_cf("conf.low"),
    ci_high  = get_cf("conf.high"),
    bw_used  = bw_val
  )
}

# ── Plot builder: single RD panel (anchored lines + binned-mean dots) ──────────
rd_fig_make_panel <- function(d, outcome, cutoff, bw,
                              estimate, ci_low, ci_high,
                              estimator_label = "rdrobust",
                              title = "", y_label = "",
                              y_fmt = "comma") {
  d_bw <- d %>% dplyr::filter(TEMPERATURE >= cutoff - bw,
                              TEMPERATURE <= cutoff + bw)
  
  # Binned-mean dots, N >= 3 (suppresses sparse support points)
  dot_data <- d_bw %>%
    dplyr::group_by(TEMPERATURE) %>%
    dplyr::summarise(
      y_mean = mean(.data[[outcome]], na.rm = TRUE),
      n      = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= 3) %>%
    dplyr::mutate(above = TEMPERATURE >= cutoff)
  
  # Triangular kernel weights
  tri_w_fn <- function(z) { u <- abs((z - cutoff) / bw); ifelse(u <= 1, 1 - u, 0) }
  
  left_df  <- d_bw %>%
    dplyr::filter(TEMPERATURE <  cutoff) %>%
    dplyr::mutate(xc = TEMPERATURE - cutoff, .y = .data[[outcome]])
  right_df <- d_bw %>%
    dplyr::filter(TEMPERATURE >= cutoff) %>%
    dplyr::mutate(xc = TEMPERATURE - cutoff, .y = .data[[outcome]])
  
  fl <- if (nrow(left_df)  >= 5)
    tryCatch(lm(.y ~ xc, left_df,  weights = tri_w_fn(left_df$TEMPERATURE)),
             error = function(e) NULL) else NULL
  fr <- if (nrow(right_df) >= 5)
    tryCatch(lm(.y ~ xc, right_df, weights = tri_w_fn(right_df$TEMPERATURE)),
             error = function(e) NULL) else NULL
  
  # Prediction sequences extending to the cutoff on each side
  left_seq  <- data.frame(TEMPERATURE = seq(cutoff - bw, cutoff,       by = 0.01),
                          xc          = seq(-bw,          0,            by = 0.01))
  right_seq <- data.frame(TEMPERATURE = seq(cutoff,       cutoff + bw,  by = 0.01),
                          xc          = seq(0,             bw,           by = 0.01))
  if (!is.null(fl)) left_seq$pred  <- predict(fl,  left_seq)
  if (!is.null(fr)) right_seq$pred <- predict(fr, right_seq)
  
  # Anchor right line: shift so visual gap at cutoff == estimate (Option 3)
  if (!is.null(fl) && !is.null(fr) && !is.na(estimate)) {
    shift          <- (predict(fl, data.frame(xc = 0)) + estimate) -
      predict(fr, data.frame(xc = 0))
    right_seq$pred <- right_seq$pred + shift
  }
  
  # Y-axis format: percent for binary admit, comma for counts
  y_scale <- switch(y_fmt,
                    percent = ggplot2::scale_y_continuous(
                      labels = scales::percent_format(accuracy = 0.1)),
                    comma   = ggplot2::scale_y_continuous(labels = scales::comma),
                    ggplot2::scale_y_continuous()
  )
  
  sub_txt <- if (!is.na(estimate)) {
    sprintf("%s  |  RD = %.3f [%.3f, %.3f]  |  h = %.2f\u00b0F",
            estimator_label, estimate, ci_low, ci_high, bw)
  } else {
    paste(estimator_label, "| Estimation failed")
  }
  
  ggplot2::ggplot() +
    # Bandwidth boundary markers
    ggplot2::geom_vline(xintercept = c(cutoff - bw, cutoff + bw),
                        linetype = "dotted", color = "gray70", linewidth = 0.5) +
    # Cutoff
    ggplot2::geom_vline(xintercept = cutoff,
                        linetype = "dashed", color = "gray35", linewidth = 0.8) +
    # Left fitted line
    { if (!is.null(fl) && "pred" %in% names(left_seq))
      ggplot2::geom_line(data = left_seq,
                         ggplot2::aes(x = TEMPERATURE, y = pred),
                         color = "#4575b4", linewidth = 1.1) } +
    # Right fitted line (anchored)
    { if (!is.null(fr) && "pred" %in% names(right_seq))
      ggplot2::geom_line(data = right_seq,
                         ggplot2::aes(x = TEMPERATURE, y = pred),
                         color = "#d73027", linewidth = 1.1) } +
    # Dots sized by N
    ggplot2::geom_point(data = dot_data,
                        ggplot2::aes(x = TEMPERATURE, y = y_mean,
                                     color = above, size = n),
                        alpha = 0.85) +
    ggplot2::scale_color_manual(
      values = c("FALSE" = "#4575b4", "TRUE" = "#d73027"), guide = "none") +
    ggplot2::scale_size_continuous(
      name = "N", range = c(2, 6),
      guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_x_continuous(
      breaks = seq(floor((cutoff - bw) * 2) / 2,
                   ceiling((cutoff + bw) * 2) / 2, by = 0.5)) +
    y_scale +
    ggplot2::labs(title    = title,
                  subtitle = sub_txt,
                  x        = "Temperature at Presentation (\u00b0F)",
                  y        = y_label) +
    theme_science(base_size = 8)
}

# ── Figure assembler: 4 outcomes × 2 estimator rows for one bandwidth ──────────
rd_fig_build <- function(d, outcomes, labels, yfmts, cutoff,
                         h, bw_label, cov_cols) {
  message("  Building: ", bw_label)
  
  panels_rob <- panels_hon <- vector("list", length(outcomes))
  
  for (i in seq_along(outcomes)) {
    out  <- outcomes[i]
    lbl  <- labels[i]
    yfmt <- yfmts[i]
    
    # rdrobust
    est_r    <- rd_fig_run_robust(d, out, cutoff, h = h)
    bw_r     <- if (!is.null(est_r)) est_r$bw_used else ifelse(is.null(h), 0.56, h)
    panels_rob[[i]] <- if (!is.null(est_r)) {
      rd_fig_make_panel(d, out, cutoff, bw_r,
                        est_r$estimate, est_r$ci_low, est_r$ci_high,
                        estimator_label = "rdrobust",
                        title = lbl, y_label = lbl, y_fmt = yfmt)
    } else patchwork::plot_spacer()
    
    # RDHonest
    est_h    <- rd_fig_run_honest(d, out, cutoff, cov_cols, h = h)
    bw_h     <- if (!is.null(est_h)) est_h$bw_used else ifelse(is.null(h), 0.56, h)
    panels_hon[[i]] <- if (!is.null(est_h)) {
      rd_fig_make_panel(d, out, cutoff, bw_h,
                        est_h$estimate, est_h$ci_low, est_h$ci_high,
                        estimator_label = "RDHonest",
                        title = lbl, y_label = lbl, y_fmt = yfmt)
    } else patchwork::plot_spacer()
  }
  
  top_row <- patchwork::wrap_plots(panels_rob, nrow = 1)
  bot_row <- patchwork::wrap_plots(panels_hon, nrow = 1)
  
  (top_row / bot_row) +
    patchwork::plot_annotation(
      title   = bw_label,
      caption = paste0(
        "Top row: rdrobust (triangular kernel, local linear, HC1 SE, DEMO_TIME covariates). ",
        "Bottom row: RDHonest (honest CIs for coarsened running variable; ",
        "Kolesár & Rothe 2018; DEMO_TIME covariates via pre-residualization). ",
        "Dots = mean outcome at each 0.1\u00b0F support point, sized by N (N \u2265 3). ",
        "Lines anchored so gap at cutoff equals the covariate-adjusted estimate."
      ),
      theme = ggplot2::theme(
        plot.title   = ggplot2::element_text(face = "bold", size = 11),
        plot.caption = ggplot2::element_text(size = 7, color = "gray40")
      )
    )
}

# ── Run all 4 bandwidth conditions and save ────────────────────────────────────
message("Running RD figure suite (4 bandwidth conditions × 4 outcomes × 2 estimators)...")

for (i in seq_along(rd_fig_bw_grid)) {
  fig_out <- rd_fig_build(
    d        = df,
    outcomes = rd_fig_outcomes,
    labels   = rd_fig_labels,
    yfmts    = rd_fig_yfmts,
    cutoff   = rd_fig_cutoff,
    h        = rd_fig_bw_grid[[i]],
    bw_label = rd_fig_bw_labs[i],
    cov_cols = rd_fig_cov_cols
  )
  ggplot2::ggsave(
    filename = file.path(output_dir, paste0(rd_fig_fnames[i], ".png")),
    plot     = fig_out,
    width    = 14, height = 7, dpi = 300
  )
  message("  Saved: ", rd_fig_fnames[i], ".png")
}
message("Done.")








