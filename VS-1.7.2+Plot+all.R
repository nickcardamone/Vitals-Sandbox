# --- 1. Single-outcome RD shaded plot (no covariates, p=1) -------------------
RDShadedPlotSingle <- function(data,
                               yvar,
                               cutoff,
                               h,
                               estimate = NULL,
                               ci_low = NULL,
                               ci_high = NULL,
                               bins = 60,
                               left_color = "red2",
                               right_color = "red2",
                               point_color = "skyblue2",
                               shade_fill = "grey90",
                               line_size = 1.1,
                               point_size = 3,
                               point_alpha = 0.9,
                               file = NULL,
                               width = 900,
                               height = 600, 
                               method_filter = NULL, 
                               warnings = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")
  if (!all(c("TEMPERATURE", yvar) %in% names(data))) stop("Needed columns missing")
  if (is.null(h) || !is.numeric(h) || h <= 0) stop("Invalid bandwidth h")
  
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
  bdat <- rbind(make_bins(left_all, bins_left),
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
  
  subtitle <- paste0("h=", format(h, digits=4))
  if (!is.null(estimate) && !is.na(estimate)) {
    subtitle <- paste0(subtitle, " | est=", format(estimate, digits=4))
    if (!is.null(ci_low) && !is.null(ci_high) && !any(is.na(c(ci_low, ci_high)))) {
      subtitle <- paste0(subtitle, " (", format(ci_low, digits=4), ", ", format(ci_high, digits=4), ")")
    }
  }
  
  ytop = max(bdat$y_mean)
  
  axis_low = 0
  axis_high = if_else(ytop <= .1, .1, 
                      if_else(ytop > .1 & ytop <= 1, 1, 
                              if_else(ytop > 1 & ytop <= 10, 10, 50)))
  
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
      data = bdat,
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
  
  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height)
    print(p)
    grDevices::dev.off()
  }
p
}

# --- 2. Batch wrapper: loop through outcomes in results_table ----------------
# Assumes results_table has columns: outcome, bandwidth, estimate, ci_low, ci_high
# Optional filters: method, covs (commonly from your earlier compare_all output)
batch_RD_plots <- function(dat,
                           results_table,
                           outcome_col = "outcome",
                           method_filter = "rdrobust",
                           covs_filter = NULL,
                           cutoff = 101,
                           out_dir = "rdplots_bandwidth",
                           file_prefix = "rdplot",
                           bins = 60) {
  if (!outcome_col %in% names(results_table)) stop("Outcome column missing in results_table")
  rt <- results_table
  if (!is.null(method_filter) && "method" %in% names(rt)) {
    rt <- rt[rt$method == method_filter, , drop = FALSE]
  }
  if (!is.null(covs_filter) && "covs" %in% names(rt)) {
    rt <- rt[rt$covs == covs_filter, , drop = FALSE]
  }
  needed <- c(outcome_col, "bandwidth", "estimate", "ci_low", "ci_high")
  miss <- setdiff(needed, names(rt))
  if (length(miss)) stop("Missing columns in results_table: ", paste(miss, collapse=", "))
  outcomes <- unique(rt[[outcome_col]])
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  summary_list <- vector("list", length(outcomes))
  for (i in seq_along(outcomes)) {
    yv <- outcomes[i]
    row <- rt[rt[[outcome_col]] == yv, , drop = FALSE][1, ]
    h   <- suppressWarnings(as.numeric(row$bandwidth))
    est <- suppressWarnings(as.numeric(row$estimate))
    cl  <- suppressWarnings(as.numeric(row$ci_low))
    ch  <- suppressWarnings(as.numeric(row$ci_high))
    warnings  <- suppressWarnings(as.character(row$warnings))
    method  <- suppressWarnings(as.character(row$method))

    if (is.na(h) || !(h > 0)) {
      warning("Skipping ", yv, " (invalid bandwidth)")
      next
    }
    file_path <- file.path(out_dir,
                           paste0(file_prefix, "_", gsub("[^A-Za-z0-9_-]","_", yv),
                                  "_h", format(h, digits=3), "_mod", method_filter, ".png"))
    RDShadedPlotSingle(
      data = dat,
      yvar = yv,
      cutoff = cutoff,
      h = h,
      estimate = est,
      ci_low = cl,
      ci_high = ch,
      bins = bins,
      left_color = "red2",
      right_color = "red2",
      file = file_path,
      method_filter = method,
      warnings = warnings
    ) 
    summary_list[[i]] <- data.frame(
      outcome = yv,
      bandwidth = h,
      estimate = est,
      ci_low = cl,
      ci_high = ch,
      file = normalizePath(file_path, winslash = "\\", mustWork = FALSE),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, summary_list)
}


# Example usage:
RDShadedPlotSingle(yvar = "count_L",
            cutoff = 101,
            h = 0.333615509,
            data = analysis_ds,
            estimate = 0.339824123,
            ci_low = 0.131984666,
            ci_high = 0.547663579,
            method_filter = "RDHonest2",
            warning = "Warning!",
            file = "output/rdplots/rdplot_count_L.png") 

# Example usage:
RDShadedPlotSingle(yvar = "count_R",
                   cutoff = 101,
                   h = 0.5,
                   data = analysis_ds,
                   estimate = 0.103452548,
                   ci_low = 0.035776753,
                   ci_high = 0.171128344,
                   file = "output/rdplots/rdplot_count_M.png")



# Load model outputs:
model_CDIFF = read.csv("batch_10_7_2025/CDIFF_FULLSAMPLE.csv") 
model_LABS = read.csv("batch_10_7_2025/model_LABS.csv")  
model_RADS = read.csv("batch_10_7_2025/model_RADS.csv") 
model_MEDS = read.csv("batch_10_7_2025/model_MEDS.csv") 
model_MAIN = read.csv("batch_10_7_2025/model_MAIN.csv")

reduced = analysis_ds %>% filter(TEMPERATURE >= 100 & TEMPERATURE <= 101.9)
full = analysis_ds %>% filter(TEMPERATURE >= 99 & TEMPERATURE <= 102.9)

# Reduced

results_summary <- batch_RD_plots(reduced,
                                   results_table = model_MAIN %>% filter(window_lower == 100),
                                   outcome_col = "outcome",
                                   method_filter = c("rdrobust", "RDHonest"),
                                   covs_filter = "site_time",
                                   cutoff = 101,
                                   out_dir = "rdplots-100-101.9",
                                   bins = 60)


results_summary <- batch_RD_plots(reduced,
                                  results_table = model_CDIFF %>% filter(window_lower == 100),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-100-101.9",
                                  bins = 60)

results_summary <- batch_RD_plots(reduced,
                                  results_table = model_MEDS %>% filter(window_lower == 100),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-100-101.9",
                                  bins = 60)

results_summary <- batch_RD_plots(reduced,
                                  results_table = model_RADS %>% filter(window_lower == 100),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-100-101.9",
                                  bins = 60)


results_summary <- batch_RD_plots(reduced,
                                  results_table = model_LABS %>% filter(window_lower == 100),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-100-101.9",
                                  bins = 60)

## Bigger plots:

results_summary <- batch_RD_plots(full,
                                  results_table = model_MAIN %>% filter(scenario %in% c("c1", 
                                                                                          "c2")),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-99-102.9",
                                  bins = 60)


results_summary <- batch_RD_plots(full,
                                  results_table = model_CDIFF %>% filter(scenario %in% c("c1", 
                                                                                           "c2")),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-99-102.9",
                                  bins = 60)

results_summary <- batch_RD_plots(full,
                                  results_table = model_MEDS %>% filter(scenario %in% c("c1", 
                                                                                          "c2")),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-99-102.9",
                                  bins = 60)

results_summary <- batch_RD_plots(full,
                                  results_table = model_RADS %>% filter(scenario %in% c("c1", 
                                                                                          "c2")),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-99-102.9",
                                  bins = 60)


results_summary <- batch_RD_plots(full,
                                  results_table = model_LABS %>% filter(window_lower == 100),
                                  outcome_col = "outcome",
                                  method_filter = c("rdrobust", "RDHonest"),
                                  covs_filter = "site_time",
                                  cutoff = 101,
                                  out_dir = "rdplots-99-102.9",
                                  bins = 60)





png_folder <- "plots"












