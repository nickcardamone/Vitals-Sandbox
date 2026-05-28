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

# ---  Data Loading and Setup ---
# Connect to databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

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
                               y_low = NULL,
                               y_high = NULL,
                               x_low = NULL,
                               x_high = NULL,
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
    
    # Apply axis limits if specified
    if (!is.null(y_low) || !is.null(y_high)) {
      p <- p + ylim(y_low, y_high)
    }
    if (!is.null(x_low) || !is.null(x_high)) {
      p <- p + xlim(x_low, x_high)
    }
    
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
    
    # Apply axis limits if specified (overrides old axis_low/axis_high)
    if (!is.null(y_low) || !is.null(y_high)) {
      p <- p + ylim(y_low, y_high)
    }
    if (!is.null(x_low) || !is.null(x_high)) {
      p <- p + xlim(x_low, x_high)
    }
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



# --- TASK 1: Analysis of Top 100 Labs and Meds ---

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



# Cohort:
# Antibiotics:

# Load dataset:

# Load main analysis dataset
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds <- analysis_ds %>% 
  filter(TEMPERATURE >= 97 & TEMPERATURE <= 104.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

# Top medications (see VS-1.3.1 Top Medications Analysis)
topmeds <- arrow::open_dataset("parquet/med_edis_orders_cprs_topmeds_sum.parquet") %>% collect()
toplabs <- arrow::open_dataset("parquet/edis_orders_cprs_toplabs_sum.parquet")  %>% collect()
cdiff_dx <- open_dataset("parquet/cdiff_dx_analysis.parquet")  %>% collect()
analysis_ds_with_icu <- open_dataset("parquet/analysis_ds_with_icu.parquet") %>% collect()

med_edis_orders_cprs_abx <- open_dataset("parquet/med_edis_orders_cprs_abx.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID)) %>%
  group_by(EDISLogSID) %>%
  dplyr::summarize(
    any_ABX = max(is_any_M),
    any_top3_ABX = sum(is_top3_M)) %>% collect()

analysis_ds_cdiff <- open_dataset("parquet/analysis_ds_cdiff.parquet") %>%
  group_by(EDISLogSID) %>%
  summarize(
         any_lab_diff90 = max(lab_diff90), 
         any_lab_diff180 = max(lab_diff180), 
         any_lab_diff365 = max(lab_diff365)) %>% collect()

# Join:
analysis_ds <- analysis_ds %>%
  left_join(cdiff_dx, by = "EDISLogSID") %>%
  left_join(med_edis_orders_cprs_abx, by = "EDISLogSID") %>%
  left_join(topmeds, by = "EDISLogSID") %>%
  left_join(toplabs, by = "EDISLogSID") %>% 
  left_join(analysis_ds_with_icu, by = "EDISLogSID") %>% 
  left_join(analysis_ds_cdiff, by = "EDISLogSID")

# Replace NA values with 0 for certain count variables, create certain lab outcomes
setDT(analysis_ds)
analysis_ds <- analysis_ds[, `:=`(
  any_ABX = coalesce(any_ABX, 0),
  any_top3_ABX = coalesce(any_top3_ABX, 0),
  comorb_sum = coalesce(comorb_sum, 0),
  days_inpatient = coalesce(days_inpatient, 0),
  count_L = coalesce(count_L, 0),
  count_M = coalesce(count_M, 0),
  any_sodium_chloride = coalesce(any_sodium_chloride, 0), 
  any_acetaminophen = coalesce(any_acetaminophen, 0), 
  any_ondansetron = coalesce(any_ondansetron, 0), 
  any_prednisone = coalesce(any_prednisone, 0),
  any_BLOODCULTURE = coalesce(any_BLOODCULTURE, 0), 
  any_LACTIC = coalesce(any_LACTIC, 0), 
  any_URINALYSIS = coalesce(any_URINALYSIS, 0), 
  icu_any_30 = coalesce(icu_any_30, 0), 
  icu_any_60 = coalesce(icu_any_60, 0), 
  icu_any_90 = coalesce(icu_any_90, 0), 
  icu_medical_30 = coalesce(icu_medical_30, 0), 
  icu_medical_60 = coalesce(icu_medical_60, 0), 
  icu_medical_90 = coalesce(icu_medical_90, 0)
)]

analysis_ds <- analysis_ds[, `:=`(
any_CBC = coalesce(any_CBC, 0),
any_CBCDIFF = coalesce(any_CBCDIFF, 0)
)]

analysis_ds <- analysis_ds %>% mutate(any_CBC = if_else(any_CBC == 1 | any_CBCDIFF == 1, 1, 0))

analysis_ds %>% write_parquet("parquet/analysis_ds-11-24-2025.parquet")
analysis_ds <- open_dataset("parquet/analysis_ds-11-24-2025.parquet")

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

sta3n_visn_xw <- rbind.data.frame(visnPre2015, visn2016, visn2017) %>% mutate(visn_date = ymd(visn_date))

setDT(sta3n_visn_xw)
setDT(analysis_ds)

sta3n_visn_xw[, site := as.character(site)]
analysis_ds[, site := as.character(site)]

setkey(sta3n_visn_xw, site, visn_date)
setkey(analysis_ds, site)

# Fast join:
# Take coding of first VISN in which the arrival date is after the VISN date
analysis_ds_visn <- sta3n_visn_xw[analysis_ds, on = "site", allow.cartesian = TRUE][
  PatientArrivalDateTime >= visn_date
][
  order(visn_date), .SD[1], by = EDISLogSID
]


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

overall_result <- analyze_outcome(analysis_ds_visn, "admit", cutoff = 101, 
                          covs = c("hour", "weekday", "month", "year"), 
                          covs_label = "time_controls", 
                          method = "rdrobust", 
                          h_override = 0.56)


overall_result <- bind_rows(overall_result)

overall_result_fin <- overall_result[1, 1:12]

visn_combined_results <- bind_rows(visn_results)
visn_combined_results <- bind_rows(overall_result_fin,visn_combined_results)

write.csv(visn_combined_results, "visn_admission_analysis.csv", row.names = FALSE)
visn_combined_results <- read.csv("visn_admission_analysis.csv")

visn_combined_results <- visn_combined_results %>% mutate(VISN = if_else(is.na(VISN), "Overall", as.character(VISN)))

ggplot(visn_combined_results, aes(x = estimate, y = reorder(VISN, -estimate))) + 
  geom_point() +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high)) +
  ylab("VISN") +
  xlim(-.1, .2) +
  geom_vline(xintercept = 0, linetype = "dashed") + 
  ggtitle("Distribution of estimates for admission, by VISN")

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

analysis_ds  <- analysis_ds %>%
  left_join(analysis_ds_cdiff, by = "EDISLogSID")

# Define placebo outcomes
placebo_outcomes <- c("Age", "female", "whitenonhsp", "comorb_sum", "days_inpatient", "PULSE", "SYSBP", "O2")

# Define main outcomes
main_outcomes <- c(
  "count_L", "count_M", "admit", "dead30", "icu_any_30",
  "any_BLOODCULTURE", "any_LACTIC", "any_URINALYSIS", "any_CBC",
  "any_sodium_chloride", "any_acetaminophen", "any_ABX", "any_top3_ABX",  
  "any_ondansetron", "any_prednisone",
  # C.diff outcomes
  "any_lab_diff90", "any_lab_diff180", "dx_diff90", "dx_diff180"
)

# Create "whitenonhsp" variable, clean vital variables 
analysis_ds <- analysis_ds %>% mutate(whitenonhsp = if_else(raceeth == "WHITE", 1, 0))
analysis_ds <- analysis_ds %>% mutate(O2 = if_else(O2 >= 0 & O2 <= 100 & O2 == floor(O2), O2, NA)) 
analysis_ds <- analysis_ds %>% mutate(PULSE = if_else(PULSE >= 0 & PULSE <= 250, PULSE, NA)) 
analysis_ds <- analysis_ds %>% mutate(SYSBP = if_else(SYSBP >= 0 & SYSBP <= 300, SYSBP, NA)) 

# Run analysis for placebo outcomes (for results table only)
covs_reduced <- c("site", "hour", "weekday", "month", "year")
placebo_results <- list()

for(outcome in placebo_outcomes) {
  cat("Analyzing placebo outcome:", outcome, "\n")
  result <- analyze_outcome(analysis_ds, outcome, cutoff = 101, 
                            covs = covs_reduced, 
                            covs_label = "site_time", 
                            method = "rdrobust", 
                            h_override = 0.56)
  placebo_results[[outcome]] <- result$summary
}

# Run analysis for main outcomes (for results table only)
main_results <- list()

for(outcome in main_outcomes) {
  cat("Analyzing main outcome:", outcome, "\n")
  result <- analyze_outcome(analysis_ds, outcome, cutoff = 101, 
                            covs = covs_reduced, 
                            covs_label = "site_time", 
                            method = "rdrobust", 
                            h_override = 0.56)
  main_results[[outcome]] <- result$summary
}

# C.diff outcomes with Dan restriction (dx_diffprior == 0)
main_results_cdiff_restricted <- list()
analysis_ds_cdiff_restricted <- analysis_ds %>% filter(dx_diffprior == 0)

cdiff_outcomes <- c("any_lab_diff90", "any_lab_diff180", "dx_diff90", "dx_diff180")

for(outcome in cdiff_outcomes) {
  cat("Analyzing C.diff outcome (Dan restriction):", outcome, "\n")
  result <- analyze_outcome(analysis_ds_cdiff_restricted, outcome, cutoff = 101, 
                            covs = covs_reduced, 
                            covs_label = "site_time_cdiff_restricted", 
                            method = "rdrobust", 
                            h_override = 0.56)
  main_results_cdiff_restricted[[outcome]] <- result$summary
}

# Combine all results into one table
placebo_results <- bind_rows(placebo_results) 
main_results <- bind_rows(main_results) 
main_results_cdiff_restricted <- bind_rows(main_results_cdiff_restricted) 
  
all_outcomes_results <- bind_rows(
  placebo_results,
  main_results,
  main_results_cdiff_restricted
)

write.csv(all_outcomes_results, "all_outcomes_analysis.csv", row.names = FALSE)

# --- Create Individual Plots with Manual Axis Control ---
if (!dir.exists("outcome_plots")) dir.create("outcome_plots")

# Plot: Age
cat("Creating plot for: Age\n")
result_age <- analyze_outcome(analysis_ds, "Age", cutoff = 101, 
                              covs = covs_reduced, 
                              covs_label = "site_time", 
                              method = "rdrobust", 
                              h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "Age",
  cutoff = 101,
  h = result_age$summary$bandwidth[1],
  estimate = result_age$summary$estimate[1],
  ci_low = result_age$summary$ci_low[1],
  ci_high = result_age$summary$ci_high[1],
  fitted_values = result_age$fitted_values,
  raw_means = result_age$raw_means,
  y_low = 40,
  y_high = 70,
  x_low = 98,
  x_high = 103,
  file = "outcome_plots/plot_Age.png",
  method_filter = "rdrobust",
  warnings = result_age$summary$warnings[1]
)

# Plot: Female
result_female <- analyze_outcome(analysis_ds, "female", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "female",
  cutoff = 101,
  h = result_female$summary$bandwidth[1],
  estimate = result_female$summary$estimate[1],
  ci_low = result_female$summary$ci_low[1],
  ci_high = result_female$summary$ci_high[1],
  fitted_values = result_female$fitted_values,
  raw_means = result_female$raw_means,
  y_low = 0,
  y_high = 0.2,
  file = "outcome_plots/plot_female.png",
  method_filter = "rdrobust",
  warnings = result_female$summary$warnings[1]
)

# Plot: White Non-Hispanic
result_white <- analyze_outcome(analysis_ds, "whitenonhsp", cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "whitenonhsp",
  cutoff = 101,
  h = result_white$summary$bandwidth[1],
  estimate = result_white$summary$estimate[1],
  ci_low = result_white$summary$ci_low[1],
  ci_high = result_white$summary$ci_high[1],
  fitted_values = result_white$fitted_values,
  raw_means = result_white$raw_means,
  y_low = 0.4,
  y_high = 0.7,
  file = "outcome_plots/plot_whitenonhsp.png",
  method_filter = "rdrobust",
  warnings = result_white$summary$warnings[1]
)

# Plot: Comorbidity Sum
result_comorb <- analyze_outcome(analysis_ds, "comorb_sum", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "comorb_sum",
  cutoff = 101,
  h = result_comorb$summary$bandwidth[1],
  estimate = result_comorb$summary$estimate[1],
  ci_low = result_comorb$summary$ci_low[1],
  ci_high = result_comorb$summary$ci_high[1],
  fitted_values = result_comorb$fitted_values,
  raw_means = result_comorb$raw_means,
  y_low = 1,
  y_high = 4,
  file = "outcome_plots/plot_comorb_sum.png",
  method_filter = "rdrobust",
  warnings = result_comorb$summary$warnings[1]
)

# Plot: Days Inpatient
cat("Creating plot for: days_inpatient\n")
result_days <- analyze_outcome(analysis_ds, "days_inpatient", cutoff = 101, 
                               covs = covs_reduced, 
                               covs_label = "site_time", 
                               method = "rdrobust", 
                               h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "days_inpatient",
  cutoff = 101,
  h = result_days$summary$bandwidth[1],
  estimate = result_days$summary$estimate[1],
  ci_low = result_days$summary$ci_low[1],
  ci_high = result_days$summary$ci_high[1],
  fitted_values = result_days$fitted_values,
  raw_means = result_days$raw_means,
  file = "outcome_plots/plot_days_inpatient.png",
  method_filter = "rdrobust",
  warnings = result_days$summary$warnings[1]
)

# Plot: Pulse
result_pulse <- analyze_outcome(analysis_ds, "PULSE", cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "PULSE",
  cutoff = 101,
  h = result_pulse$summary$bandwidth[1],
  estimate = result_pulse$summary$estimate[1],
  ci_low = result_pulse$summary$ci_low[1],
  ci_high = result_pulse$summary$ci_high[1],
  fitted_values = result_pulse$fitted_values,
  raw_means = result_pulse$raw_means,
  y_low = 80,
  y_high = 110,
  x_low = 98,
  x_high = 103,
  file = "outcome_plots/plot_PULSE.png",
  method_filter = "rdrobust",
  warnings = result_pulse$summary$warnings[1]
)

# Plot: Systolic BP
result_sysbp <- analyze_outcome(analysis_ds, "SYSBP", cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "SYSBP",
  cutoff = 101,
  h = result_sysbp$summary$bandwidth[1],
  estimate = result_sysbp$summary$estimate[1],
  ci_low = result_sysbp$summary$ci_low[1],
  ci_high = result_sysbp$summary$ci_high[1],
  fitted_values = result_sysbp$fitted_values,
  raw_means = result_sysbp$raw_means,
  y_low = 120,
  y_high = 140,
  file = "outcome_plots/plot_SYSBP.png",
  method_filter = "rdrobust",
  warnings = result_sysbp$summary$warnings[1]
)

# Plot: O2 Saturation
cat("Creating plot for: O2\n")
result_o2 <- analyze_outcome(analysis_ds, "O2", cutoff = 101, 
                             covs = covs_reduced, 
                             covs_label = "site_time", 
                             method = "rdrobust", 
                             h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "O2",
  cutoff = 101,
  h = result_o2$summary$bandwidth[1],
  estimate = result_o2$summary$estimate[1],
  ci_low = result_o2$summary$ci_low[1],
  ci_high = result_o2$summary$ci_high[1],
  fitted_values = result_o2$fitted_values,
  raw_means = result_o2$raw_means,
  y_low = 94,
  y_high = 98,
  file = "outcome_plots/plot_O2.png",
  method_filter = "rdrobust",
  warnings = result_o2$summary$warnings[1]
)

# --- Main Outcomes Plots ---

# Plot: Lab Orders (count_L)
cat("Creating plot for: count_L\n")
result_countL <- analyze_outcome(analysis_ds, "count_L", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "count_L",
  cutoff = 101,
  h = result_countL$summary$bandwidth[1],
  estimate = result_countL$summary$estimate[1],
  ci_low = result_countL$summary$ci_low[1],
  ci_high = result_countL$summary$ci_high[1],
  fitted_values = result_countL$fitted_values,
  raw_means = result_countL$raw_means,
  file = "outcome_plots/plot_count_L.png",
  method_filter = "rdrobust",
  warnings = result_countL$summary$warnings[1]
)

# Plot: Medication Orders (count_M)
cat("Creating plot for: count_M\n")
result_countM <- analyze_outcome(analysis_ds, "count_M", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "count_M",
  cutoff = 101,
  h = result_countM$summary$bandwidth[1],
  estimate = result_countM$summary$estimate[1],
  ci_low = result_countM$summary$ci_low[1],
  ci_high = result_countM$summary$ci_high[1],
  fitted_values = result_countM$fitted_values,
  raw_means = result_countM$raw_means,
  file = "outcome_plots/plot_count_M.png",
  method_filter = "rdrobust",
  warnings = result_countM$summary$warnings[1]
)

# Plot: Admission
cat("Creating plot for: admit\n")
result_admit <- analyze_outcome(analysis_ds, "admit", cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "admit",
  cutoff = 101,
  h = result_admit$summary$bandwidth[1],
  estimate = result_admit$summary$estimate[1],
  ci_low = result_admit$summary$ci_low[1],
  ci_high = result_admit$summary$ci_high[1],
  fitted_values = result_admit$fitted_values,
  raw_means = result_admit$raw_means,
  y_low = 0.3,
  y_high = 0.6,
  file = "outcome_plots/plot_admit.png",
  method_filter = "rdrobust",
  warnings = result_admit$summary$warnings[1]
)

# Plot: Sodium Chloride
cat("Creating plot for: any_sodium_chloride\n")
result_sodium <- analyze_outcome(analysis_ds, "any_sodium_chloride", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_sodium_chloride",
  cutoff = 101,
  h = result_sodium$summary$bandwidth[1],
  estimate = result_sodium$summary$estimate[1],
  ci_low = result_sodium$summary$ci_low[1],
  ci_high = result_sodium$summary$ci_high[1],
  fitted_values = result_sodium$fitted_values,
  raw_means = result_sodium$raw_means,
  file = "outcome_plots/plot_any_sodium_chloride.png",
  method_filter = "rdrobust",
  warnings = result_sodium$summary$warnings[1]
)

# Plot: Acetaminophen
cat("Creating plot for: any_acetaminophen\n")
result_acetam <- analyze_outcome(analysis_ds, "any_acetaminophen", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_acetaminophen",
  cutoff = 101,
  h = result_acetam$summary$bandwidth[1],
  estimate = result_acetam$summary$estimate[1],
  ci_low = result_acetam$summary$ci_low[1],
  ci_high = result_acetam$summary$ci_high[1],
  fitted_values = result_acetam$fitted_values,
  raw_means = result_acetam$raw_means,
  file = "outcome_plots/plot_any_acetaminophen.png",
  method_filter = "rdrobust",
  warnings = result_acetam$summary$warnings[1]
)

# Plot: Any Antibiotics
cat("Creating plot for: any_abx\n")
result_abx <- analyze_outcome(analysis_ds, "any_abx", cutoff = 101, 
                              covs = covs_reduced, 
                              covs_label = "site_time", 
                              method = "rdrobust", 
                              h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_abx",
  cutoff = 101,
  h = result_abx$summary$bandwidth[1],
  estimate = result_abx$summary$estimate[1],
  ci_low = result_abx$summary$ci_low[1],
  ci_high = result_abx$summary$ci_high[1],
  fitted_values = result_abx$fitted_values,
  raw_means = result_abx$raw_means,
  file = "outcome_plots/plot_any_abx.png",
  method_filter = "rdrobust",
  warnings = result_abx$summary$warnings[1]
)

# Plot: Top 3 Antibiotics
cat("Creating plot for: any_abxtop3\n")
result_abxtop3 <- analyze_outcome(analysis_ds, "any_abxtop3", cutoff = 101, 
                                  covs = covs_reduced, 
                                  covs_label = "site_time", 
                                  method = "rdrobust", 
                                  h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_abxtop3",
  cutoff = 101,
  h = result_abxtop3$summary$bandwidth[1],
  estimate = result_abxtop3$summary$estimate[1],
  ci_low = result_abxtop3$summary$ci_low[1],
  ci_high = result_abxtop3$summary$ci_high[1],
  fitted_values = result_abxtop3$fitted_values,
  raw_means = result_abxtop3$raw_means,
  file = "outcome_plots/plot_any_abxtop3.png",
  method_filter = "rdrobust",
  warnings = result_abxtop3$summary$warnings[1]
)

# Plot: Ondansetron
cat("Creating plot for: any_ondansetron\n")
result_ondan <- analyze_outcome(analysis_ds, "any_ondansetron", cutoff = 101, 
                                covs = covs_reduced, 
                                covs_label = "site_time", 
                                method = "rdrobust", 
                                h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_ondansetron",
  cutoff = 101,
  h = result_ondan$summary$bandwidth[1],
  estimate = result_ondan$summary$estimate[1],
  ci_low = result_ondan$summary$ci_low[1],
  ci_high = result_ondan$summary$ci_high[1],
  fitted_values = result_ondan$fitted_values,
  raw_means = result_ondan$raw_means,
  file = "outcome_plots/plot_any_ondansetron.png",
  method_filter = "rdrobust",
  warnings = result_ondan$summary$warnings[1]
)

# Plot: Prednisone
cat("Creating plot for: any_prednisone\n")
result_pred <- analyze_outcome(analysis_ds, "any_prednisone", cutoff = 101, 
                               covs = covs_reduced, 
                               covs_label = "site_time", 
                               method = "rdrobust", 
                               h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "any_prednisone",
  cutoff = 101,
  h = result_pred$summary$bandwidth[1],
  estimate = result_pred$summary$estimate[1],
  ci_low = result_pred$summary$ci_low[1],
  ci_high = result_pred$summary$ci_high[1],
  fitted_values = result_pred$fitted_values,
  raw_means = result_pred$raw_means,
  file = "outcome_plots/plot_any_prednisone.png",
  method_filter = "rdrobust",
  warnings = result_pred$summary$warnings[1]
)

# --- C.diff Outcomes Plots (All patients) ---

# Plot: C.diff 90 days
cat("Creating plot for: count_diff90\n")
result_diff90 <- analyze_outcome(analysis_ds, "count_diff90", cutoff = 101, 
                                 covs = covs_reduced, 
                                 covs_label = "site_time", 
                                 method = "rdrobust", 
                                 h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "count_diff90",
  cutoff = 101,
  h = result_diff90$summary$bandwidth[1],
  estimate = result_diff90$summary$estimate[1],
  ci_low = result_diff90$summary$ci_low[1],
  ci_high = result_diff90$summary$ci_high[1],
  fitted_values = result_diff90$fitted_values,
  raw_means = result_diff90$raw_means,
  file = "outcome_plots/plot_count_diff90_all.png",
  method_filter = "rdrobust_all",
  warnings = result_diff90$summary$warnings[1]
)

# Plot: C.diff 180 days
cat("Creating plot for: count_diff180\n")
result_diff180 <- analyze_outcome(analysis_ds, "count_diff180", cutoff = 101, 
                                  covs = covs_reduced, 
                                  covs_label = "site_time", 
                                  method = "rdrobust", 
                                  h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "count_diff180",
  cutoff = 101,
  h = result_diff180$summary$bandwidth[1],
  estimate = result_diff180$summary$estimate[1],
  ci_low = result_diff180$summary$ci_low[1],
  ci_high = result_diff180$summary$ci_high[1],
  fitted_values = result_diff180$fitted_values,
  raw_means = result_diff180$raw_means,
  file = "outcome_plots/plot_count_diff180_all.png",
  method_filter = "rdrobust_all",
  warnings = result_diff180$summary$warnings[1]
)

# Plot: C.diff Lab 90 days
cat("Creating plot for: lab_diff90\n")
result_labdiff90 <- analyze_outcome(analysis_ds, "lab_diff90", cutoff = 101, 
                                    covs = covs_reduced, 
                                    covs_label = "site_time", 
                                    method = "rdrobust", 
                                    h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "lab_diff90",
  cutoff = 101,
  h = result_labdiff90$summary$bandwidth[1],
  estimate = result_labdiff90$summary$estimate[1],
  ci_low = result_labdiff90$summary$ci_low[1],
  ci_high = result_labdiff90$summary$ci_high[1],
  fitted_values = result_labdiff90$fitted_values,
  raw_means = result_labdiff90$raw_means,
  file = "outcome_plots/plot_lab_diff90_all.png",
  method_filter = "rdrobust_all",
  warnings = result_labdiff90$summary$warnings[1]
)

# Plot: C.diff Lab 365 days
cat("Creating plot for: lab_diff365\n")
result_labdiff365 <- analyze_outcome(analysis_ds, "lab_diff365", cutoff = 101, 
                                     covs = covs_reduced, 
                                     covs_label = "site_time", 
                                     method = "rdrobust", 
                                     h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds,
  yvar = "lab_diff365",
  cutoff = 101,
  h = result_labdiff365$summary$bandwidth[1],
  estimate = result_labdiff365$summary$estimate[1],
  ci_low = result_labdiff365$summary$ci_low[1],
  ci_high = result_labdiff365$summary$ci_high[1],
  fitted_values = result_labdiff365$fitted_values,
  raw_means = result_labdiff365$raw_means,
  file = "outcome_plots/plot_lab_diff365_all.png",
  method_filter = "rdrobust_all",
  warnings = result_labdiff365$summary$warnings[1]
)

# --- C.diff Outcomes Plots (Dan Restriction: dx_diffprior == 0) ---

# Plot: C.diff 90 days (restricted)
cat("Creating plot for: count_diff90 (restricted)\n")
result_diff90_r <- analyze_outcome(analysis_ds_cdiff_restricted, "count_diff90", cutoff = 101, 
                                   covs = covs_reduced, 
                                   covs_label = "site_time", 
                                   method = "rdrobust", 
                                   h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds_cdiff_restricted,
  yvar = "count_diff90",
  cutoff = 101,
  h = result_diff90_r$summary$bandwidth[1],
  estimate = result_diff90_r$summary$estimate[1],
  ci_low = result_diff90_r$summary$ci_low[1],
  ci_high = result_diff90_r$summary$ci_high[1],
  fitted_values = result_diff90_r$fitted_values,
  raw_means = result_diff90_r$raw_means,
  file = "outcome_plots/plot_count_diff90_restricted.png",
  method_filter = "rdrobust_restricted",
  warnings = result_diff90_r$summary$warnings[1]
)

# Plot: C.diff 180 days (restricted)
cat("Creating plot for: count_diff180 (restricted)\n")
result_diff180_r <- analyze_outcome(analysis_ds_cdiff_restricted, "count_diff180", cutoff = 101, 
                                    covs = covs_reduced, 
                                    covs_label = "site_time", 
                                    method = "rdrobust", 
                                    h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds_cdiff_restricted,
  yvar = "count_diff180",
  cutoff = 101,
  h = result_diff180_r$summary$bandwidth[1],
  estimate = result_diff180_r$summary$estimate[1],
  ci_low = result_diff180_r$summary$ci_low[1],
  ci_high = result_diff180_r$summary$ci_high[1],
  fitted_values = result_diff180_r$fitted_values,
  raw_means = result_diff180_r$raw_means,
  file = "outcome_plots/plot_count_diff180_restricted.png",
  method_filter = "rdrobust_restricted",
  warnings = result_diff180_r$summary$warnings[1]
)

# Plot: C.diff Lab 90 days (restricted)
cat("Creating plot for: lab_diff90 (restricted)\n")
result_labdiff90_r <- analyze_outcome(analysis_ds_cdiff_restricted, "lab_diff90", cutoff = 101, 
                                      covs = covs_reduced, 
                                      covs_label = "site_time", 
                                      method = "rdrobust", 
                                      h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds_cdiff_restricted,
  yvar = "lab_diff90",
  cutoff = 101,
  h = result_labdiff90_r$summary$bandwidth[1],
  estimate = result_labdiff90_r$summary$estimate[1],
  ci_low = result_labdiff90_r$summary$ci_low[1],
  ci_high = result_labdiff90_r$summary$ci_high[1],
  fitted_values = result_labdiff90_r$fitted_values,
  raw_means = result_labdiff90_r$raw_means,
  file = "outcome_plots/plot_lab_diff90_restricted.png",
  method_filter = "rdrobust_restricted",
  warnings = result_labdiff90_r$summary$warnings[1]
)

# Plot: C.diff Lab 365 days (restricted)
cat("Creating plot for: lab_diff365 (restricted)\n")
result_labdiff365_r <- analyze_outcome(analysis_ds_cdiff_restricted, "lab_diff365", cutoff = 101, 
                                       covs = covs_reduced, 
                                       covs_label = "site_time", 
                                       method = "rdrobust", 
                                       h_override = 0.56)
RDShadedPlotSingle(
  data = analysis_ds_cdiff_restricted,
  yvar = "lab_diff365",
  cutoff = 101,
  h = result_labdiff365_r$summary$bandwidth[1],
  estimate = result_labdiff365_r$summary$estimate[1],
  ci_low = result_labdiff365_r$summary$ci_low[1],
  ci_high = result_labdiff365_r$summary$ci_high[1],
  fitted_values = result_labdiff365_r$fitted_values,
  raw_means = result_labdiff365_r$raw_means,
  file = "outcome_plots/plot_lab_diff365_restricted.png",
  method_filter = "rdrobust_restricted",
  warnings = result_labdiff365_r$summary$warnings[1]
)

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






