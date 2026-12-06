#' 28_revision_operational_analyses.R
#'
#' Purpose:
#'   Operational questions raised in review:
#'     1. Alert rule and false alarms (Reviewer BN, comment 2): each model's
#'        probability cutoff is set in TRAINING at 90% specificity, then applied
#'        unchanged to the holdout; report sensitivity, specificity, PPV, and
#'        false alarms per state-year. Also the two simplest public-data rules:
#'        wastewater score >= 4 ("High"/"Very High") at t-k, and "ED was
#'        already rising" (rising-growth status at t-k).
#'     2. Regional heterogeneity (Reviewer P, comment 1): the pooled models'
#'        holdout gains evaluated within each Census region, block bootstrap
#'        within region.
#'     3. Lead time (Reviewer P, comment 2): per state-season, the week the
#'        wastewater score vs ED percent visits first rose past the halfway
#'        point between the season's minimum and peak, and the peak weeks;
#'        lead = ED week - wastewater week (positive = wastewater earlier).
#'        Plus the lag at which 3-week changes in wastewater best correlate
#'        with 3-week changes in ED, per state.
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv
#'   - data/interim/ed_weekly.csv
#'
#' Output:
#'   - results/tables/revision/r_alert_rule.csv
#'   - results/tables/revision/r_region.csv
#'   - results/tables/revision/r_lead_time_state_season.csv
#'   - results/tables/revision/r_lead_time_summary.csv
#'   - results/tables/revision/r_change_xcorr_summary.csv

source("src/revision_utils.R")

set.seed(20261021)
B <- 2000

any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
d <- build_growth_data(any_cov, ed_weekly)

## ---- 1. Alert rule at 90% training specificity ---------------------------------------

alert_metrics <- function(alert, y, state_weeks) {
  tp <- sum(alert == 1 & y == 1); fp <- sum(alert == 1 & y == 0)
  fn <- sum(alert == 0 & y == 1); tn <- sum(alert == 0 & y == 0)
  tibble(sensitivity = tp / (tp + fn), specificity = tn / (tn + fp), ppv = tp / (tp + fp),
         alerts_per_state_year = (tp + fp) / (state_weeks / 52),
         false_alarms_per_state_year = fp / (state_weeks / 52))
}

alert <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks) {
    sub_all <- model_frame(d, pathogen, lag_weeks)
    out <- list()
    for (bl in c("original", "rich")) {
      fe <- fit_eval(sub_all, baseline = bl)
      for (mod in c("baseline", "combined")) {
        m <- if (mod == "baseline") fe$m_base else fe$m_comb
        p_train <- predict(m, newdata = fe$train, type = "response")
        cutoff <- quantile(p_train[fe$train$rising_t == 0], 0.90, na.rm = TRUE)
        p_test <- if (mod == "baseline") fe$p_base else fe$p_comb
        out[[length(out) + 1]] <- bind_cols(
          tibble(pathogen, lag_weeks, rule = paste0(bl, " ED baseline", if (mod == "combined") " + wastewater")),
          alert_metrics(as.integer(p_test > cutoff), fe$y, nrow(fe$test)))
      }
    }
    fe <- fit_eval(sub_all)   # same holdout rows for the simple rules
    out[[length(out) + 1]] <- bind_cols(tibble(pathogen, lag_weeks, rule = "Wastewater score >= 4 only"),
                                        alert_metrics(fe$test$wval_alert, fe$y, nrow(fe$test)))
    out[[length(out) + 1]] <- bind_cols(tibble(pathogen, lag_weeks, rule = "ED already rising only"),
                                        alert_metrics(fe$test$rising_prior, fe$y, nrow(fe$test)))
    bind_rows(out)
  })

write_csv(alert, "results/tables/revision/r_alert_rule.csv")
cat("--- Alert rules in the holdout (model cutoffs fixed at 90% training specificity) ---\n")
print(as.data.frame(alert |> mutate(across(where(is.numeric) & !lag_weeks, ~ round(.x, 3)))))

## ---- 2. Census regions ------------------------------------------------------------------

census_region <- c(
  setNames(rep("Northeast", 9), c("Connecticut", "Maine", "Massachusetts", "New Hampshire", "Rhode Island",
                                  "Vermont", "New Jersey", "New York", "Pennsylvania")),
  setNames(rep("Midwest", 12), c("Illinois", "Indiana", "Michigan", "Ohio", "Wisconsin", "Iowa", "Kansas",
                                 "Minnesota", "Missouri", "Nebraska", "North Dakota", "South Dakota")),
  setNames(rep("South", 17), c("Delaware", "District of Columbia", "Florida", "Georgia", "Maryland",
                               "North Carolina", "South Carolina", "Virginia", "West Virginia", "Alabama",
                               "Kentucky", "Mississippi", "Tennessee", "Arkansas", "Louisiana", "Oklahoma",
                               "Texas")),
  setNames(rep("West", 13), c("Arizona", "Colorado", "Idaho", "Montana", "Nevada", "New Mexico", "Utah",
                              "Wyoming", "Alaska", "California", "Hawaii", "Oregon", "Washington"))
)
stopifnot(length(census_region) == 51)

region <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
    fe <- fit_eval(model_frame(d, pathogen, lag_weeks), baseline = baseline)
    reg <- census_region[as.character(fe$test$state)]
    purrr::map_dfr(c("Northeast", "Midwest", "South", "West"), function(r) {
      keep <- which(reg == r)
      fr <- fe; fr$test <- fe$test[keep, ]; fr$y <- fe$y[keep]
      fr$p_base <- fe$p_base[keep]; fr$p_comb <- fe$p_comb[keep]; fr$n_test <- length(keep)
      bind_cols(tibble(pathogen, lag_weeks, baseline, region = r, n_states = n_distinct(fr$test$state)),
                point_metrics(fr), boot_gain_ci(fr, boot_indices(fr$test, B, "block", L = 6)))
    })
  })

write_csv(region, "results/tables/revision/r_region.csv")
cat("\n--- AUC gain by Census region (pooled model, block bootstrap within region) ---\n")
print(as.data.frame(region |> transmute(pathogen, lag_weeks, baseline, region, n_states, n_test,
                                        auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- 3. Lead time ---------------------------------------------------------------------------

series <- any_cov |>
  filter(number_reporting_sites >= 3) |>
  select(state, week_end, pathogen, wval, ed = ed_percent_visits)

## Season windows: RSV/influenza one winter season (Aug 1 - Jul 31); COVID-19
## winter (Oct 1 - Mar 31) and summer (Jun 1 - Sep 30) waves separately.
season_of <- function(pathogen, week_end) {
  y <- as.integer(format(week_end, "%Y")); m <- as.integer(format(week_end, "%m"))
  if (pathogen == "COVID-19") {
    ifelse(m >= 10, paste0(y, "-", y + 1, " winter"),
           ifelse(m <= 3, paste0(y - 1, "-", y, " winter"),
                  ifelse(m >= 6 & m <= 9, paste0(y, " summer"), NA_character_)))
  } else {
    ifelse(m >= 8, paste0(y, "-", y + 1), paste0(y - 1, "-", y))
  }
}

halfway_week <- function(x, weeks) {
  pk <- which.max(x)
  lo <- min(x[seq_len(pk)])
  thr <- lo + 0.5 * (x[pk] - lo)
  below <- which(x[seq_len(pk)] < thr)
  if (length(below) == 0) return(as.Date(NA))
  weeks[max(below) + 1]
}

lead_state_season <- series |>
  group_by(pathogen) |>
  mutate(season = season_of(first(pathogen), week_end)) |>
  ungroup() |>
  filter(!is.na(season)) |>
  arrange(state, pathogen, season, week_end) |>
  group_by(state, pathogen, season) |>
  filter(n() >= 12) |>
  summarise(
    first_week = min(week_end),
    ww_onset = halfway_week(wval, week_end), ed_onset = halfway_week(ed, week_end),
    ww_peak = week_end[which.max(wval)], ed_peak = week_end[which.max(ed)],
    ww_range = max(wval) - min(wval), ed_ratio = max(ed) / max(min(ed), 1e-6),
    .groups = "drop"
  ) |>
  ## drop seasons whose rise began before data start, and flat seasons
  filter(!is.na(ww_onset), !is.na(ed_onset), ww_onset > first_week + 14, ed_onset > first_week + 14,
         ww_range >= 1, ed_ratio >= 2) |>
  mutate(onset_lead_wk = as.integer(ed_onset - ww_onset) / 7,
         peak_lead_wk = as.integer(ed_peak - ww_peak) / 7)

lead_summary <- lead_state_season |>
  group_by(pathogen) |>
  summarise(n_state_seasons = n(),
            onset_lead_median = median(onset_lead_wk),
            onset_lead_q1 = quantile(onset_lead_wk, 0.25), onset_lead_q3 = quantile(onset_lead_wk, 0.75),
            pct_ww_onset_earlier = mean(onset_lead_wk > 0), pct_same_week = mean(onset_lead_wk == 0),
            peak_lead_median = median(peak_lead_wk),
            peak_lead_q1 = quantile(peak_lead_wk, 0.25), peak_lead_q3 = quantile(peak_lead_wk, 0.75),
            .groups = "drop")

write_csv(lead_state_season, "results/tables/revision/r_lead_time_state_season.csv")
write_csv(lead_summary, "results/tables/revision/r_lead_time_summary.csv")
cat("\n--- Lead time (weeks; positive = wastewater earlier), state-seasons ---\n")
print(as.data.frame(lead_summary))
cat("\nBy season:\n")
print(as.data.frame(lead_state_season |> group_by(pathogen, season) |>
  summarise(n = n(), onset_lead_median = median(onset_lead_wk), peak_lead_median = median(peak_lead_wk),
            .groups = "drop")))

## Cross-correlation of 3-week changes, per state: lag L maximising
## cor(ww change at t-L, ED change at t), L in -3..4 (positive = wastewater leads)
xcorr <- any_cov |>
  arrange(state, pathogen, week_end) |>
  group_by(state, pathogen) |>
  mutate(dww = wval - lag(wval, 3)) |>
  ungroup() |>
  left_join(ed_weekly |> arrange(state, pathogen, week_end) |> group_by(state, pathogen) |>
              mutate(ded = ed_percent_visits - lag(ed_percent_visits, 3)) |> ungroup() |>
              select(state, pathogen, week_end, ded), by = c("state", "pathogen", "week_end")) |>
  filter(number_reporting_sites >= 3)

xcorr_best <- xcorr |>
  group_by(state, pathogen) |>
  filter(n() >= 80) |>
  group_modify(function(x, ...) {
    full <- tibble(week_end = seq(min(x$week_end), max(x$week_end), by = 7)) |> left_join(x, by = "week_end")
    r <- sapply(-3:4, function(L) {
      ww <- if (L >= 0) dplyr::lag(full$dww, L) else dplyr::lead(full$dww, -L)
      suppressWarnings(cor(ww, full$ded, use = "complete.obs", method = "spearman"))
    })
    tibble(best_lag = (-3:4)[which.max(r)], best_r = max(r), r_lag0 = r[4])
  }) |>
  ungroup()

xcorr_summary <- xcorr_best |>
  group_by(pathogen) |>
  summarise(n_states = n(), best_lag_median = median(best_lag),
            best_lag_q1 = quantile(best_lag, 0.25), best_lag_q3 = quantile(best_lag, 0.75),
            pct_best_lag_positive = mean(best_lag > 0), median_best_r = median(best_r),
            median_r_lag0 = median(r_lag0), .groups = "drop")

write_csv(xcorr_summary, "results/tables/revision/r_change_xcorr_summary.csv")
cat("\n--- Lag maximising correlation of 3-week changes (positive = wastewater leads) ---\n")
print(as.data.frame(xcorr_summary))
