## Vitals Sandbox — Bandwidth Selection & rdrobust Batch Runner
## Purpose: (1) Select bandwidth via rdbwselect on count_L
##          (2) Run rdrobust across all outcomes at that fixed bandwidth.
## Nick Cardamone

suppressPackageStartupMessages({
  library(dplyr)
  library(rdrobust)
  library(arrow)
  library(data.table)
  library(tidyverse)
})

# ── Parameters ────────────────────────────────────────────────────────────────
cutoff <- 101
#bw     <- 0.56   # pre-selected from rdbwselect

# ── Load & prepare data ───────────────────────────────────────────────────────
analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>%
  filter(
    TEMPERATURE >= 97 & TEMPERATURE <= 104.9,
    TEMPERATURE == floor(TEMPERATURE * 10) / 10   # keep 1-decimal readings only
  ) %>%
  dplyr::mutate(
    non_white = if_else(raceeth != "WHITE", 1, 0),
    female    = if_else(gender  == "F",     1, 0)
  ) %>%
  collect()

setDT(analysis_ds)
analysis_ds[, `:=`(
  count_L    = coalesce(count_L,    0L),
  count_R    = coalesce(count_R,    0L),
  count_M    = coalesce(count_M,    0L),
  comorb_sum = coalesce(comorb_sum, 0),
  #icu_any_30 = coalesce(icu_any_30, 0L),
  #cdiff_30d  = coalesce(cdiff_30d,  0L),
  dead30     = coalesce(dead30,     0L),
  admit      = coalesce(admit,      0L)
)]

# Age bins (needed for DEMO_TIME model)
age_breaks <- c(-Inf, 25, seq(30, 90, by = 5), Inf)
age_labels  <- c("<25", paste(seq(25, 85, by = 5), seq(29, 89, by = 5), sep = "-"), ">90")
analysis_ds[, age_bin := as.factor(cut(Age, breaks = age_breaks,
                                       labels = age_labels, right = FALSE))]

# ── Step 1: Bandwidth selection on count_L ────────────────────────────────────
# The bandwidth is a property of the running variable + density, not the outcome.
# We use count_L (highest-variance outcome) so its MSE-optimal bw is conservative
# for smoother outcomes. One pre-specified bandwidth avoids outcome-specific fishing.
bw_sel <- rdbwselect(
  y          = analysis_ds$count_M,
  x          = analysis_ds$TEMPERATURE,
  c          = cutoff,
  covs       = cbind(analysis_ds$site, analysis_ds$hour, analysis_ds$weekday, analysis_ds$month, analysis_ds$year),
  p          = 1,
  kernel     = "triangular",
  masspoints = "adjust",
  vce        = "hc1",
  all = TRUE
)
print(summary(bw_sel))

bw_mse <- bw_sel$bws[1,1] # ["h (left]

cat(sprintf("\nMSE-optimal bandwidth (count_L): %.4f  →  using fixed bw = %.2f\n\n",
            bw_mse, bw))

#Step 2: Core rdrobust 
run_rdrobust <- function(dat, outcome, cutoff = 101, bw = 0.56,
                         model = c("NULL", "TIME", "DEMO_TIME")) {
  model <- match.arg(model)
  
  if (!(outcome %in% names(dat))) {
    warning("Outcome not found: ", outcome); return(NULL)
  }
  
  y_raw <- dat[[outcome]]
  x_raw <- dat$TEMPERATURE
  keep  <- is.finite(x_raw) & is.finite(y_raw)
  y <- y_raw[keep]; x <- x_raw[keep]; d <- dat[keep, ]
  
  covs_matrix <- switch(model,
                        "NULL"      = NULL,
                        "TIME"      = cbind(d$site, d$hour, d$weekday, d$month, d$year),
                        "DEMO_TIME" = cbind(d$site, d$hour, d$weekday, d$month, d$year,
                                            d$age_bin, d$comorb_sum, d$raceeth, d$female)
  )
  
  fit <- tryCatch(
    rdrobust::rdrobust(
      y          = y,
      x          = x,
      c          = cutoff,
      covs       = covs_matrix,
      h          = c(bw, bw),
      p          = 1,
      kernel     = "uniform",
      masspoints = "adjust",
      vce        = "hc1"
    ),
    error = function(e) {
      warning("rdrobust failed for ", outcome, " (", model, "): ", e$message)
      NULL
    }
  )
  if (is.null(fit)) return(NULL)
  
  in_bw      <- dat[is.finite(dat$TEMPERATURE) &
                      dat$TEMPERATURE >= cutoff - bw &
                      dat$TEMPERATURE <= cutoff + bw, ]
  mean_in_bw <- mean(in_bw[[outcome]], na.rm = TRUE)
  estimate   <- as.numeric(fit$coef[1])
  se_val     <- as.numeric(fit$se[1])
  ci_low     <- as.numeric(fit$ci[1, 1])
  ci_high    <- as.numeric(fit$ci[1, 2])
  
  tibble(
    outcome    = outcome,
    model      = model,
    bandwidth  = bw,
    n_below    = as.integer(sum(in_bw$TEMPERATURE <  cutoff, na.rm = TRUE)),
    n_above    = as.integer(sum(in_bw$TEMPERATURE >= cutoff, na.rm = TRUE)),
    n_in_bw    = as.integer(nrow(in_bw)),
    mean_in_bw = round(mean_in_bw, 4),
    estimate   = round(estimate, 4),
    se         = round(se_val, 4),
    ci_low     = round(ci_low,  4),
    ci_high    = round(ci_high, 4),
    p_value    = round(2 * (1 - pnorm(abs(estimate / se_val))), 4),
    pct_change = round(100 * estimate / mean_in_bw, 2)
  )
}

# ── Step 3: Batch runner ──────────────────────────────────────────────────────
run_batch <- function(dat, outcomes, model = "DEMO_TIME", bw = 0.56, cutoff = 101) {
  purrr::map_dfr(outcomes, \(o) {
    message(sprintf("  running: %-20s  model = %s", o, model))
    run_rdrobust(dat, o, cutoff = cutoff, bw = bw, model = model)
  })
}

# ── Step 4: Outcome lists ─────────────────────────────────────────────────────
outcomes_main   <- c("count_L", "count_R", "count_M", "admit")
outcomes_health <- c("dead30")
outcomes_all    <- c(outcomes_main, outcomes_health)

# ── Step 5: Run all three specifications ──────────────────────────────────────
message("--- NULL model (no covariates) ---")
results_null      <- run_batch(analysis_ds, outcomes_all, model = "NULL")

message("--- TIME model (site + hour + weekday + month + year) ---")
results_time      <- run_batch(analysis_ds, outcomes_all, model = "TIME")

message("--- DEMO_TIME model (TIME + age_bin + comorb_sum + raceeth + female) ---")
results_demo_time <- run_batch(analysis_ds, outcomes_all, model = "DEMO_TIME")

results_all <- bind_rows(results_null, results_time, results_demo_time) %>%
  arrange(outcome, model)

print(results_all)

# ── Step 6: Save ──────────────────────────────────────────────────────────────
write.csv(results_all, "rd_results_all_specifications.csv", row.names = FALSE)

