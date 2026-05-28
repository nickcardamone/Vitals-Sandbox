# Combined RD Analysis Script
# This script combines plotting functions with analysis functions and accomplishes the requested tasks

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
})

# --- Helper Functions ---

# --- 1. Single-outcome RD shaded plot (no covariates, p=1) ---
RDShadedPlotSingle <- function(data,
                               yvar,
                               cutoff,
                               h = 0.56,
                               estimate = NULL,
                               ci_low = NULL,
                               ci_high = NULL,
                               fitted_values = NULL,
                               raw_means = NULL,
                               bins = 60,
                               left_color = "red2",
                               right_color = "red2",
                               point_color = "skyblue2",
                               raw_point_color = "gray60",
                               shade_fill = "grey90",
                               line_size = 1.1,
                               point_size = 3,
                               point_alpha = 0.9,
                               raw_point_size = 2,
                               raw_point_alpha = 0.6,
                               file = NULL,
                               width = 900,
                               height = 600, 
                               method_filter = NULL, 
                               warnings = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")
  
  # If fitted_values dataframe is provided, use it for plotting
  if (!is.null(fitted_values) && is.data.frame(fitted_values) && !is.null(raw_means) && is.data.frame(raw_means)) {
    # Use fitted values for lines within bandwidth
    plot_data <- fitted_values %>%
      filter(!is.na(y_fitted))
    
    if (nrow(plot_data) == 0) stop("No fitted values available for plotting")
    
    grid_left <- plot_data %>% filter(side == "left")
    grid_right <- plot_data %>% filter(side == "right")
    
    # Use raw means for points across full range
    point_data_raw <- raw_means
    
    # Use fitted values as points within bandwidth (overlaid)
    point_data_fitted <- plot_data
    
    ytop <- max(c(plot_data$y_fitted, raw_means$y_raw_mean), na.rm = TRUE)
    
  } else {
    # Fall back to original binning approach
    if (!all(c("TEMPERATURE", yvar) %in% names(data))) stop("Needed columns missing")
    
    data <- as.data.frame(data)
    df <- data[, c("TEMPERATURE", yvar)]
    names(df) <- c("x","y")
    df <- df[!is.na(df$x) & !is.na(df$y), , drop = FALSE]
    if (!nrow(df)) stop("No data after NA removal")
    
    # Binning full support
    bins_left <- max(5, floor(bins/2))
    bins_right <- max(5, bins - bins_left)
    make_bins <- function(d, nb) {
      if (!nrow(d)) return(d[FALSE, ])
      qs <- unique(quantile(d$x, seq(0,1,length.out = nb+1), na.rm = TRUE))
      if (length(qs) < 2) {
        return(data.frame(x_mean = mean(d$x), y_mean = mean(d$y), n = nrow(d)))
      }
      d$B <- cut(d$x, qs, include.lowest = TRUE, labels = FALSE)
      agg <- aggregate(cbind(x, y) ~ B, d, mean)
      agg$n <- as.integer(table(d$B)[as.character(agg$B)])
      names(agg)[names(agg)=="x"] <- "x_mean"
      names(agg)[names(agg)=="y"] <- "y_mean"
      agg
    }
    left_all  <- df[df$x < cutoff, , drop = FALSE]
    right_all <- df[df$x >= cutoff, , drop = FALSE]
    point_data <- rbind(make_bins(left_all, bins_left),
                        make_bins(right_all, bins_right))
    
    # Data inside bandwidth
    in_bw <- df[df$x >= cutoff - h & df$x <= cutoff + h, , drop = FALSE]
    left_w  <- in_bw[in_bw$x < cutoff, , drop = FALSE]
    right_w <- in_bw[in_bw$x >= cutoff, , drop = FALSE]
    
    tri_w <- function(z) { u <- abs((z - cutoff)/h); ifelse(u <= 1, 1 - u, 0) }
    
    fit_left <- fit_right <- NULL
    if (nrow(left_w) >= 5) {
      left_w$xc <- left_w$x - cutoff
      fit_left <- tryCatch(lm(y ~ xc, left_w, weights = tri_w(left_w$x)), error = function(e) NULL)
    }
    if (nrow(right_w) >= 5) {
      right_w$xc <- right_w$x - cutoff
      fit_right <- tryCatch(lm(y ~ xc, right_w, weights = tri_w(right_w$x)), error = function(e) NULL)
    }
    
    grid_left  <- data.frame(x = seq(cutoff - h, cutoff, length.out = 100))
    grid_left$xc <- grid_left$x - cutoff
    grid_right <- data.frame(x = seq(cutoff, cutoff + h, length.out = 100))
    grid_right$xc <- grid_right$x - cutoff
    grid_left$yhat  <- if (!is.null(fit_left))  predict(fit_left, grid_left)  else NA
    grid_right$yhat <- if (!is.null(fit_right)) predict(fit_right, grid_right) else NA
    
    ytop = max(point_data$y_mean)
  }
  
  subtitle <- paste0("h=", format(h, digits=4))
  if (!is.null(estimate) && !is.na(estimate)) {
    subtitle <- paste0(subtitle, " | est=", format(estimate, digits=4))
    if (!is.null(ci_low) && !is.null(ci_high) && !any(is.na(c(ci_low, ci_high)))) {
      subtitle <- paste0(subtitle, " (", format(ci_low, digits=4), ", ", format(ci_high, digits=4), ")")
    }
  }

  
  # Build plot based on data source
  if (!is.null(fitted_values) && is.data.frame(fitted_values) && !is.null(raw_means) && is.data.frame(raw_means)) {
    p <- ggplot2::ggplot() +
      ggplot2::annotate("rect",
                        xmin = cutoff - h, xmax = cutoff + h,
                        ymin = -Inf, ymax = Inf,
                        fill = shade_fill, alpha = 0.5) +
      # Raw data points across full range (gray)
      ggplot2::geom_point(
        data = point_data_raw,
        ggplot2::aes(x = TEMPERATURE, y = y_raw_mean),
        color = raw_point_color,
        size = raw_point_size,
        alpha = raw_point_alpha
      ) +
      # Fitted regression lines within bandwidth
      ggplot2::geom_line(
        data = grid_left,
        ggplot2::aes(x = TEMPERATURE, y = y_fitted),
        color = left_color,
        linewidth = line_size,
        na.rm = TRUE
      ) +
      ggplot2::geom_line(
        data = grid_right,
        ggplot2::aes(x = TEMPERATURE, y = y_fitted),
        color = right_color,
        linewidth = line_size,
        na.rm = TRUE
      ) +
      # Covariate-adjusted fitted points within bandwidth (overlaid on top)
      ggplot2::geom_point(
        data = point_data_fitted,
        ggplot2::aes(x = TEMPERATURE, y = y_fitted),
        color = point_color,
        size = point_size,
        alpha = point_alpha
      ) +
      ggplot2::geom_vline(xintercept = cutoff, color = "black", linewidth = 0.6) +
      ggplot2::labs(x = "TEMPERATURE", y = yvar, subtitle = subtitle) +
      theme_light(base_size = 14) +
      ggplot2::theme(
        plot.subtitle = ggplot2::element_text(size = 12),
        axis.title = ggplot2::element_text(size = 14),
        axis.text  = ggplot2::element_text(size = 12)
      ) + 
      labs(title = paste0(yvar, " ~ ", method_filter), caption = paste0(" ", warnings))
  } else {
    p <- ggplot2::ggplot() +
      ggplot2::annotate("rect",
                        xmin = cutoff - h, xmax = cutoff + h,
                        ymin = -Inf, ymax = Inf,
                        fill = shade_fill, alpha = 0.5) +
      ggplot2::geom_line(
        data = grid_left,
        ggplot2::aes(x = x, y = yhat),
        color = left_color,
        linewidth = line_size,
        na.rm = TRUE
      ) +
      ggplot2::geom_line(
        data = grid_right,
        ggplot2::aes(x = x, y = yhat),
        color = right_color,
        linewidth = line_size,
        na.rm = TRUE
      ) +
      ggplot2::geom_point(
        data = point_data,
        ggplot2::aes(x = x_mean, y = y_mean),
        color = point_color,
        size = point_size,
        alpha = point_alpha
      ) +
      ylim(axis_low, axis_high) +
      ggplot2::geom_vline(xintercept = cutoff, color = "black", linewidth = 0.6) +
      ggplot2::labs(x = "TEMPERATURE", y = yvar, subtitle = subtitle) +
      theme_light(base_size = 14) +
      ggplot2::theme(
        plot.subtitle = ggplot2::element_text(size = 12),
        axis.title = ggplot2::element_text(size = 14),
        axis.text  = ggplot2::element_text(size = 12)
      ) + 
      labs(title = paste0(yvar, " ~ ", method_filter), caption = paste0(" ", warnings))
  }
  
  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height)
    print(p)
    grDevices::dev.off()
  }
  p
}

# --- 3. Analysis Functions ---

# Run analysis for one outcome and a chosen method
analyze_outcome <- function(dat, outcome, cutoff = 101, covs = NULL, covs_label = "site_time", method = "rdrobust", h_override = 0.56) {
  method <- match.arg(method)
  warn_vec <- character()
  capture_warning <- function(expr) {
    withCallingHandlers(expr, warning = function(w) { warn_vec <<- c(warn_vec, conditionMessage(w)); invokeRestart("muffleWarning") })
  }
  
  if (!(outcome %in% names(dat))) {
    warn_vec <- c(warn_vec, paste0("Outcome not found: ", outcome))
    return(list(
      summary = tibble(method = method, covs = covs_label, outcome = outcome, bandwidth = NA_real_, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = paste(unique(warn_vec), collapse = " | ")),
      fitted_values = NULL,
      raw_means = NULL
    ))
  }
  
  # Select needed columns and remove NA / NaN / Inf in outcome (y) and TEMPERATURE
  df <- dat %>%
    dplyr::select(TEMPERATURE, y = dplyr::all_of(outcome), dplyr::any_of(covs)) %>%
    dplyr::filter(!is.na(TEMPERATURE) & is.finite(TEMPERATURE) & !is.na(y) & is.finite(y))
  
  if (!nrow(df)) {
    warn_vec <- c(warn_vec, "No non-missing rows after filtering")
    return(list(
      summary = tibble(method = method, covs = covs_label, outcome = outcome, bandwidth = NA_real_, n = 0L, eff_obs = 0L, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pct_change = NA_real_, mean_in_bw = NA_real_, warnings = paste(unique(warn_vec), collapse = " | ")),
      fitted_values = NULL,
      raw_means = NULL
    ))
  }
  
  # Calculate raw means for ALL temperatures in the full data
  raw_means_df <- df %>%
    group_by(TEMPERATURE) %>%
    summarize(y_raw_mean = mean(y, na.rm = TRUE), n_obs_raw = n(), .groups = "drop") %>%
    arrange(TEMPERATURE)
  
  # Use fixed bandwidth of 0.56
  bw_use <- 0.56
  
  # Subset to +/- bw_use for fitting and stats
  in_bw <- df %>% dplyr::filter(TEMPERATURE >= cutoff - bw_use & TEMPERATURE <= cutoff + bw_use)
  n_in_bw <- nrow(in_bw)
  mean_in_bw <- if (n_in_bw > 0) mean(in_bw$y, na.rm = TRUE) else NA_real_
  estimate <- se <- ci_low <- ci_high <- NA_real_
  
  # Fit local linear regression models on each side
  left_w  <- in_bw[in_bw$TEMPERATURE < cutoff, , drop = FALSE]
  right_w <- in_bw[in_bw$TEMPERATURE >= cutoff, , drop = FALSE]
  
  tri_w <- function(z) { u <- abs((z - cutoff)/bw_use); ifelse(u <= 1, 1 - u, 0) }
  
  fit_left <- fit_right <- NULL
  if (nrow(left_w) >= 5) {
    left_w$xc <- left_w$TEMPERATURE - cutoff
    fit_left <- tryCatch(lm(y ~ xc, left_w, weights = tri_w(left_w$TEMPERATURE)), error = function(e) NULL)
  }
  if (nrow(right_w) >= 5) {
    right_w$xc <- right_w$TEMPERATURE - cutoff
    fit_right <- tryCatch(lm(y ~ xc, right_w, weights = tri_w(right_w$TEMPERATURE)), error = function(e) NULL)
  }
  
  # Create fitted values data frame for each unique temperature in bandwidth
  # Extended to include the cutoff point for both sides to ensure connection
  fitted_values_df <- NULL
  if (!is.null(fit_left) || !is.null(fit_right)) {
    unique_temps <- sort(unique(in_bw$TEMPERATURE))
    
    # Ensure cutoff is included for both sides
    left_temps <- unique_temps[unique_temps < cutoff]
    if (length(left_temps) > 0 && max(left_temps) < cutoff) {
      left_temps <- c(left_temps, cutoff)
    }
    right_temps <- unique_temps[unique_temps >= cutoff]
    if (length(right_temps) > 0 && min(right_temps) > cutoff) {
      right_temps <- c(cutoff, right_temps)
    }
    
    # Create left side fitted values
    left_df <- NULL
    if (!is.null(fit_left) && length(left_temps) > 0) {
      left_df <- data.frame(TEMPERATURE = left_temps, xc = left_temps - cutoff)
      left_df$y_fitted <- predict(fit_left, left_df)
      left_df$side <- "left"
    }
    
    # Create right side fitted values
    right_df <- NULL
    if (!is.null(fit_right) && length(right_temps) > 0) {
      right_df <- data.frame(TEMPERATURE = right_temps, xc = right_temps - cutoff)
      right_df$y_fitted <- predict(fit_right, right_df)
      right_df$side <- "right"
    }
    
    # Combine fitted values
    fitted_values_df <- bind_rows(left_df, right_df)
    
    # Add raw observed means for each temperature in bandwidth
    temp_means <- in_bw %>%
      group_by(TEMPERATURE) %>%
      summarize(y_observed = mean(y, na.rm = TRUE), n_obs = n(), .groups = "drop")
    
    fitted_values_df <- fitted_values_df %>%
      left_join(temp_means, by = "TEMPERATURE") %>%
      select(TEMPERATURE, y_fitted, y_observed, n_obs, side)
  }
  
  # Get RD estimate using rdrobust
  if (method == "rdrobust") {
    rd_fit <- capture_warning(tryCatch(rdrobust::rdrobust(y = df$y, x = df$TEMPERATURE, c = cutoff, h = c(bw_use, bw_use), p = 1, kernel = "uniform", masspoints = "adjust", vce = "hc1"), error = function(e) { warn_vec <<- c(warn_vec, paste0("rdrobust failed: ", conditionMessage(e))); NULL }))
    if (!is.null(rd_fit)) {
      idx <- 1L
      if (!is.null(rd_fit$coef) && length(rd_fit$coef) >= idx) estimate <- as.numeric(rd_fit$coef[idx])
      if (!is.null(rd_fit$se) && length(rd_fit$se) >= idx) se <- as.numeric(rd_fit$se[idx])
      if (!is.null(rd_fit$ci) && nrow(rd_fit$ci) >= idx) { ci_low <- as.numeric(rd_fit$ci[idx,1]); ci_high <- as.numeric(rd_fit$ci[idx,2]) }
      if ((is.na(ci_low) || is.na(ci_high)) && !is.na(estimate) && !is.na(se)) { ci_low <- estimate - 1.96*se; ci_high <- estimate + 1.96*se }
    }
  }
  
  pct_change <- ifelse(is.na(mean_in_bw) || mean_in_bw == 0 || is.na(estimate), NA_real_, round(100 * estimate / mean_in_bw, 3))
  
  summary_result <- tibble(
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
  
  list(
    summary = summary_result,
    fitted_values = fitted_values_df,
    raw_means = raw_means_df
  )
}
# --- 4. Data Loading and Setup ---
cat("Loading data and setting up connections...\n")

# Connect to databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Load main analysis dataset
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 97 & TEMPERATURE <= 104.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Replace NA values with 0 for certain count variables
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0),
  comorb_sum = coalesce(comorb_sum, 0),
  days_inpatient = coalesce(days_inpatient, 0)
)]

# --- TASK 2: Analysis of Top 100 Labs and Meds ---

# Extract top 100 labs:
lab_edis_orders_cprs <- read_parquet("parquet/edis_orders_filt_item2.parquet")

all_labs <- lab_edis_orders_cprs %>% filter(OrderService == "L") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), OrderableItemName) %>%
  filter(EDISLogSID %in% c(analysis_ds$EDISLogSID)) 

all_labs_names <- table(all_labs$OrderableItemName) %>% as.data.frame() %>% arrange(desc(Freq))

#write.csv(top_labs, "top_100_labs.csv", row.names = FALSE)


# Lab categorization function
categorize_labs <- function(lab_name) {
  lab_upper <- toupper(lab_name)
  
  # Category 1: Blood Culture
  if (grepl("BLOOD CULTURE|CULTURE, BLOOD", lab_upper)) {
    return("Blood Culture")
  }
  
  # Category 2: CBC (Complete Blood Count)
  # Match CBC variants including those with differential, auto diff, etc.
  cbc_patterns <- c(
    "^CBC$", "^CBC ", " CBC$", " CBC ", 
    "CBC WITH", "CBC W/", "CBC &", "CBC +", "CBC \\(",
    "COMPLETE BLOOD COUNT", "CBC PROFILE", "CBC/PLT"
  )
  if (any(sapply(cbc_patterns, function(p) grepl(p, lab_upper)))) {
    return("CBC")
  }
  
  # Category 3: Lactate/Lactic Acid
  if (grepl("LACTIC ACID|LACTATE", lab_upper)) {
    return("Lactate")
  }
  
  # Category 4: Urinalysis and Urine Culture
  if (grepl("URINALYSIS|URINE CULTURE|URINE DRUG SCREEN|CULTURE, URINE", lab_upper)) {
    return("Urinalysis/Urine Culture")
  }
  
  # Category 5: Other (for uncategorized labs)
  return("Other")
}


# Apply categorization
all_labs_names <- all_labs_names %>%
  mutate(category = sapply(OrderableItemName, categorize_labs))

# Get top 100 medications

med_edis_orders_cprs <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  filter(OrderService == "M") %>% 
  select(EDISLogSID, OrderableItemName) %>%
  distinct()

top_meds <- table(med_edis_orders_cprs$OrderableItemName) %>% as.data.frame() %>% arrange(desc(Freq)) %>% head(100)

# Extract top 100 meds for checking...
#write.csv(top_meds, "top_100_meds.csv", row.names = FALSE)

med_names <- med_edis_orders_cprs %>% 
  select(OrderableItemName) %>% 
  distinct()

med_names <- med_names %>%  
  mutate(text = iconv(OrderableItemName, "latin1", "ASCII", sub = ""),
         text = gsub("[0-9]+", "",text),
         text = gsub("[^a-zA-Z ]", "", text),
         text = toupper(text)) %>% 
  na.omit() 


# Extract drug names from string using DOPE:

ext_abx <- function(x){
  md <- parse(x) %>% 
    lookup(searchClass = F, searchCategory = F, searchSynonym = F)
  flatten(md) %>% unlist() %>% as.data.frame()
}

tract_results <- lapply(med_names$text, ext_abx)

flatten_wide <- lapply(tract_results, function(df){
  tryCatch({
    df$id <- seq_len(nrow(df))
    pivot_wider(df,  names_from = 2, values_from = 1) %>% as.data.frame() %>% remove_empty(which = "cols")
  }, error = function(e) NA)
})

result_df <- do.call(rbind.fill, lapply(flatten_wide, as.data.frame))

med_names_all <- bind_cols(med_names, result_df)

write_parquet(med_names_all, "parquet/med_names_all.parquet")

med_names_all <- open_dataset("parquet/med_names_all.parquet") %>% 
  select(OrderableItemName, `1`:`11`) %>% 
  collect()

med_names_all_long <- med_names_all %>% 
  pivot_longer(!OrderableItemName, names_to = "num", values_to = "drug_name") %>% 
  na.omit() %>%
  filter(nchar(drug_name) >= 5)

sodium_chloride = "SODIUM CHLORIDE"
acetaminophen = "ACETAMINOPHEN"
ondansetron = "ONDANSETRON"
prednisone = "PREDNISONE"

setDT(med_names_all_long)
med_names_all_long <- med_names_all_long[, `:=`(
  is_sodium_chloride = as.integer(str_detect(OrderableItemName, regex(sodium_chloride, ignore_case = T))),
  is_acetaminophen = as.integer(str_detect(drug_name, regex(acetaminophen, ignore_case = T))),
  is_ondansetron = as.integer(str_detect(drug_name, regex(ondansetron, ignore_case = T))),
  is_prednisone = as.integer(str_detect(drug_name, regex(prednisone, ignore_case = T)))
)]

med_names_all_long <- med_names_all_long[, `:=`(
  is_sodium_chloride = if_else(is_sodium_chloride == 1 & drug_name == "sodium" & num == 1, 1, 0)
)]

med_names_all_simp <- med_names_all_long %>%
  dplyr::group_by(OrderableItemName) %>%
  dplyr::summarize(
    drug_name = paste(drug_name, collapse = ";"),
    is_sodium_chloride = max(is_sodium_chloride),
    is_acetaminophen = max(is_acetaminophen),
    is_ondansetron = max(is_ondansetron),
    is_prednisone = max(is_prednisone))

med_edis_orders_cprs_topmeds <- med_edis_orders_cprs %>% 
  left_join(med_names_all_simp, by = "OrderableItemName")

setDT(med_edis_orders_cprs_topmeds)
med_edis_orders_cprs_topmeds <- med_edis_orders_cprs_topmeds[, `:=`(
  is_sodium_chloride = replace_na(is_sodium_chloride, 0),
  is_acetaminophen = replace_na(is_acetaminophen, 0),
  is_ondansetron = replace_na(is_ondansetron, 0),
  is_prednisone = replace_na(is_prednisone, 0)
)]

# Save to parquet file
write_parquet(med_edis_orders_cprs_topmeds_sum, "parquet/med_edis_orders_cprs_topmeds_sum.parquet")

med_edis_orders_cprs_topmeds <- open_dataset("parquet/med_edis_orders_cprs_topmeds.parquet") %>% select(EDISLogSID, is_sodium_chloride)

# Cohort:
# Antibiotics:
med_edis_orders_cprs_abx <- open_dataset("parquet/med_edis_orders_cprs_abx.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID))

# Top medications (see VS-1.3.1 Top Medications Analysis)
topmeds <- arrow::open_dataset("parquet/med_edis_orders_cprs_topmeds_sum.parquet") 
toplabs <- arrow::open_dataset("parquet/edis_orders_cprs_toplabs_sum.parquet") 
analysis_ds_with_icu <- open_dataset("parquet/analysis_ds_with_icu.parquet") 

# Join:
analysis_ds <- analysis_ds %>%
  left_join(med_edis_orders_cprs_abx, by = "EDISLogSID") %>%
  left_join(topmeds, by = "EDISLogSID") %>%
  left_join(toplabs, by = "EDISLogSID") %>% 
  left_join(analysis_ds_with_icu %>% select(), by = "EDISLogSID")

analysis_ds <- analysis_ds %>% collect()


# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  any_abx = if_else(count_any_ABX > 0, 1, 0),
  any_abxtop3 = if_else(count_top3_ABX > 0, 1, 0),
  comorb_sum = coalesce(comorb_sum, 0),
  days_inpatient = coalesce(days_inpatient, 0),
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0),
  count_R = coalesce(count_R, 0)
)]


# --- TASK 3: Sta3n to VISN Crosswalk and VISN-specific Analysis ---
cat("\n=== TASK 3: VISN Analysis ===\n")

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

sta3n_visn_xw <- rbind.data.frame(visnPre2015, visn2016, visn2017) %>% mutate(visn_date = ymd(visn_date))

# Add VISN to analysis dataset
analysis_ds_visn <- sta3n_visn_xw %>%
  mutate(site = as.character(site)) %>%
  inner_join(analysis_ds %>% mutate(site = as.character(site)), by = "site") %>%
  filter(PatientArrivalDateTime >= visn_date) %>% 
  arrange(visn_date) %>% 
  group_by(EDISLogSID) %>%
  slice_head(n=1)

# Run regression for each VISN
visn_results <- list()
unique_visns <- unique(analysis_ds_visn$VISN[!is.na(analysis_ds_visn$VISN)])

for(visn in unique_visns) {
  cat("Analyzing VISN", visn, "\n")
  visn_data <- analysis_ds_visn %>% filter(VISN == visn)
  
  if(nrow(visn_data) > 100) {  # Only analyze if sufficient data
    result <- analyze_outcome(visn_data, "admit", cutoff = 101, 
                              covs = c("hour", "weekday", "month", "year"), 
                              covs_label = "time_controls", 
                              method = "rdrobust", 
                              h_override = 0.56)
    result_summary <- result$summary
    result_summary$VISN <- visn
    visn_results[[as.character(visn)]] <- result_summary
  }
}

visn_combined_results <- bind_rows(visn_results)
write.csv(visn_combined_results, "visn_admission_analysis.csv", row.names = FALSE)

# --- TASK 4: Visit Distribution Graphs ---

# A. Graph visits from 97.0 to 104.9
visit_counts_full <- analysis_ds %>%
  filter(TEMPERATURE >= 97.0 & TEMPERATURE <= 104.9) %>%
  count(TEMPERATURE) %>%
  arrange(TEMPERATURE)

p1 <- ggplot(visit_counts_full, aes(x = TEMPERATURE, y = n)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  labs(title = "Number of Visits by Temperature (97.0-104.9°F)",
       x = "Temperature (°F)",
       y = "Number of Visits") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("visits_97_to_104.9.png", p1, width = 12, height = 6)

# B. Confirm bandwidth 0.56 range and create detailed graph
bandwidth_range <- analysis_ds %>%
  filter(TEMPERATURE >= 101 - 0.56 & TEMPERATURE <= 101 + 0.56)

temp_range <- range(bandwidth_range$TEMPERATURE)
cat("Bandwidth 0.56 covers temperatures from", temp_range[1], "to", temp_range[2], "\n")
cat("Number of observations in bandwidth:", nrow(bandwidth_range), "\n")

visit_counts_bw <- bandwidth_range %>%
  count(TEMPERATURE) %>%
  arrange(TEMPERATURE)

p2 <- ggplot(visit_counts_bw, aes(x = TEMPERATURE, y = n)) +
  geom_bar(stat = "identity", fill = "darkred", alpha = 0.7) +
  geom_vline(xintercept = 101, color = "black", linetype = "dashed", size = 1) +
  labs(title = "Number of Visits within Bandwidth 0.56 (Temperature Range for Analysis)",
       subtitle = paste0("Range: ", temp_range[1], "°F to ", temp_range[2], "°F (n=", nrow(bandwidth_range), ")"),
       x = "Temperature (°F)",
       y = "Number of Visits") +
  theme_minimal()

ggsave("visits_bandwidth_0.56.png", p2, width = 10, height = 6)

# --- TASK 5: Graph All Outcomes and Placebo Outcomes ---

# Define all outcomes
all_outcomes <- c(
  # Demographics and placebo outcomes
  "Age", "female", "whitenonhsp", "comorb_sum", "days_inpatient", "PULSE", "SYSBP", "O2",
  # Main outcomes
  "count_L", "count_M", "any_sodium_chloride", "any_acetaminophen", "any_abx", "any_abxtop3",  
  "admit",
  "any_ondansetron", "any_prednisone"
)
# Create "whitenonhsp" variable, clean vital variables 
analysis_ds = analysis_ds %>% mutate(whitenonhsp = if_else(raceeth == "WHITE", 1, 0))
analysis_ds = analysis_ds %>% mutate(O2  = if_else(O2>= 0 & O2 <=100 & O2 == floor(O2), O2, NA)) 
analysis_ds = analysis_ds %>% mutate(PULSE  = if_else(PULSE>= 0 & PULSE <=250, PULSE, NA)) 
analysis_ds = analysis_ds %>% mutate(SYSBP  = if_else(SYSBP>= 0 & SYSBP <=300, SYSBP, NA)) 


# Run analysis for all outcomes
all_results <- list()
covs_reduced <- c("site", "hour", "weekday", "month", "year")

for(outcome in all_outcomes) {
  cat("Analyzing outcome:", outcome, "\n")
  result <- analyze_outcome(analysis_ds, outcome, cutoff = 101, 
                            covs = covs_reduced, 
                            covs_label = "site_time", 
                            method = "rdrobust", 
                            h_override = 0.56)
  all_results[[outcome]] <- result$summary
}

all_outcomes_results <- bind_rows(all_results)
write.csv(all_outcomes_results, "all_outcomes_analysis.csv", row.names = FALSE)

# Create plots for all outcomes
if (!dir.exists("outcome_plots")) dir.create("outcome_plots")

for(outcome in c("Age")) {
  if(outcome %in% names(analysis_ds)) {
    cat("Creating plot for:", outcome, "\n")
    result <- analyze_outcome(analysis_ds, outcome, cutoff = 101, 
                              covs = covs_reduced, 
                              covs_label = "site_time", 
                              method = "rdrobust", 
                              h_override = 0.56)
    result_row <- result$summary
    
    if(nrow(result_row) > 0 && !is.na(result_row$bandwidth[1])) {
      RDShadedPlotSingle(
        data = analysis_ds,
        yvar = outcome,
        cutoff = 101,
        h = result_row$bandwidth[1],
        estimate = result_row$estimate[1],
        ci_low = result_row$ci_low[1],
        ci_high = result_row$ci_high[1],
        fitted_values = result$fitted_values,
        raw_means = result$raw_means,
        bins = 60,
        file = file.path("outcome_plots", paste0("plot_", outcome, ".png")),
        method_filter = "rdrobust"
      )
    }
  }
}

# --- TASK 6: Updated Subgroup Analysis ---

# Updated subgroup definitions (removed black, added elixhauser below 3)
subgroup_defs <- list(
  list(name = "whole_sample", filter_expr = NULL),
  list(name = "age_65_and_above", filter_expr = quote(Age >= 65)),
  list(name = "age_below_65", filter_expr = quote(Age < 65)),
  list(name = "nonhspwhite", filter_expr = quote(raceeth == "WHITE")),
  list(name = "elixhauser_below_3", filter_expr = quote(comorb_sum < 3)),
  list(name = "elixhauser_3_and_above", filter_expr = quote(comorb_sum >= 3)),
  list(name = "men", filter_expr = quote(gender == "M")),
  list(name = "women", filter_expr = quote(gender == "F"))
)

# Run subgroup analysis for main outcomes
main_outcomes <- c("count_M", "count_L", "admit")
subgroup_results <- list()

for(outcome in main_outcomes) {
  for(sg in subgroup_defs) {
    cat("Analyzing", outcome, "for subgroup", sg$name, "\n")
    
    # Apply subgroup filter
    if (is.null(sg$filter_expr)) {
      df_sub <- analysis_ds
    } else {
      df_sub <- analysis_ds %>% dplyr::filter(!!sg$filter_expr)
    }
    
    if(nrow(df_sub) > 100) {  # Only analyze if sufficient data
      result <- analyze_outcome(df_sub, outcome, cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
      result_summary <- result$summary
      result_summary$subgroup <- sg$name
      subgroup_results[[paste(outcome, sg$name, sep = "_")]] <- result_summary
    }
  }
}

subgroup_combined_results <- bind_rows(subgroup_results)
write.csv(subgroup_combined_results, "updated_subgroup_analysis.csv", row.names = FALSE)


# ============================================================================
# ICU DATA EXTRACTION (TASK 5)
# ============================================================================
# Pull ICU stays from inpatient specialty transfers
# Medical ICU = PTFCode 12
# Any ICU = PTFCode in (63, 12, 13)

# Create crosswalk to add PatientICN:
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(analysis_ds %>% select(PatientSID) %>% distinct(), by = "PatientSID", copy = T)

icns = cw_sid %>% select(PatientICN) %>% distinct()

cw_icn <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(icns, by = "PatientICN", copy = T) %>%
  collect()

dim_treating<- tbl(con_cdw, in_schema('Dim', 'TreatingSpecialty')) %>%
  select(TreatingSpecialtySID, Sta3n, SpecialtySID) %>% collect()

dim_specialty <- tbl(con_cdw, in_schema('Dim', 'Specialty')) %>%
  select(SpecialtySID, Sta3n, PTFCode) %>%
  filter(!is.na(PTFCode) & PTFCode %in% c('12', '13', '63')) %>% collect()

dim_treating <- dim_treating %>% inner_join(dim_specialty, c("SpecialtySID", "Sta3n"))

icu_data <- tbl(con_vinci, in_schema('Src', 'Inpat_SpecialtyTransfer')) %>%
  select(
    TreatingSpecialtySID,
    Sta3n,
    PatientSID,
    SpecialtyTransferDateTime
  ) %>%
  inner_join(dim_treating, by = c("TreatingSpecialtySID", "Sta3n"), copy = T
  ) %>%
  inner_join(cw_icn, by = "PatientSID", copy = T) %>%
  mutate(
    medical_icu = if_else(PTFCode == '12', 1, 0),
    any_icu = 1
  ) %>% 
  collect()

analysis_ds_compl <- analysis_ds %>%
  select(EDISLogSID, PatientSID, PatientArrivalDateTime) %>%
  left_join(cw_icn %>% select(-Sta3n), by = "PatientSID", copy = T)

analysis_ds_with_icu <- icu_data %>% 
  select(PatientICN, SpecialtyTransferDateTime, medical_icu, any_icu) %>%
  left_join(analysis_ds_compl, by = "PatientICN") %>%
  mutate(days_to_icu = as.numeric(difftime(SpecialtyTransferDateTime, PatientArrivalDateTime, units = "days"))) 

setDT(analysis_ds_with_icu)
analysis_ds_with_icu <- analysis_ds_with_icu[, `:=`(
  icu_any_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30, 1, 0),
  icu_any_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60, 1, 0),
  icu_any_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90, 1, 0),
  icu_medical_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30 & medical_icu == 1, 1, 0),
  icu_medical_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60 & medical_icu == 1, 1, 0),
  icu_medical_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90 & medical_icu == 1, 1, 0)
)]

analysis_ds_with_icu <- analysis_ds_with_icu %>% group_by(EDISLogSID) %>% 
  summarize(
    icu_any_30 = max(icu_any_30),
    icu_any_60 = max(icu_any_60),
    icu_any_90 = max(icu_any_90),
    icu_medical_30 = max(icu_medical_30),
    icu_medical_60 = max(icu_medical_60),
    icu_medical_90 = max(icu_medical_90))

analysis_ds_with_icu %>% write.parquet("parquet/analysis_ds_with_icu.parquet")

#icu_data %>% writexl::write_xlsx("icu_specialty_names.xlsx")


# 20 DRGs 


# ============================================================================
# ICU DATA EXTRACTION (TASK 5)
# ============================================================================
# Pull ICU stays from inpatient specialty transfers
# Medical ICU = PTFCode 12
# Any ICU = PTFCode in (63, 12, 13)
#dim_treating<- tbl(con_cdw, in_schema('Dim', 'TreatingSpecialty')) %>%
#  select(TreatingSpecialtySID, Sta3n, SpecialtySID) %>% collect()

dim_drgsid <- tbl(con_cdw, in_schema('Dim', 'DRG')) %>%
  select(DRGSID, Sta3n, DRG) %>% collect()

#cw_593 <- tbl(con_vinci, in_schema('Src', 'CohortCrosswalk')) %>%
#  filter(PatientSID %in% drg_593$PatientSID) %>%
#  select(PatientSID, PatientICN) %>% 
#  distinct() %>% 
#  collect()

spatient_spatient <- tbl(con_vinci, in_schema('Src', 'SPatient_Spatient')) %>%
  select(
    PatientSID,
    Gender
  ) %>% distinct()

drg_593 <- tbl(con_vinci, in_schema('Src', 'Inpat_Inpatient')) %>%
  filter(AdmitDateTime >= "2019-10-01 00:00:00" & DischargeDateTime < "2020-01-01 00:00:00" & Sta3n == 593) %>% 
  select(
    AdmitDateTime,
    DischargeDateTime,
    PatientSID,
    Sta3n,
    DischargeDRGSID
  ) %>%
  inner_join(dim_drgsid, by = c("DischargeDRGSID" = "DRGSID", "Sta3n"), copy = T
  ) %>%
  inner_join(spatient_spatient, by = "PatientSID") %>% collect()



drg_593_sum <- drg_593 %>% 
  mutate(female = if_else(Gender == "F", 1, 0)) %>% 
  group_by(DRG) %>%
  summarize(n = n(),
            female = as.numeric(mean(female))) %>% arrange(desc(n))




