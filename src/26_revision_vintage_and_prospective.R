#' 26_revision_vintage_and_prospective.R
#'
#' Purpose:
#'   Reviewer BN, comment 2 (data revisions) and comment 3 (an untouched
#'   later period):
#'     1. Rebuild the weekly state series from the 2026-10-21 vintage with the
#'        same rules as 03/04/05 (ordinal 1-5 recode, population-weighted mean,
#'        >=3 sites, Saturday week_end).
#'     2. Quantify revisions between the submitted 2026-07-04 vintage and the
#'        2026-10-21 vintage over the submitted study window: site-week
#'        category changes, state-week score changes, binary-alert flips, and
#'        ED percent-visit changes, overall and by how recent the week was at
#'        the first download.
#'     3. Rerun the main comparison (original and rich baselines) on the
#'        revised vintage over the submitted window and split.
#'     4. Prospective check: fit on everything through 2026-06-13 (end of the
#'        submitted window), thresholds from that same period, then score
#'        weeks after 2026-06-13 that no earlier analysis ever touched.
#'
#' Input:
#'   - data/raw/wastewater_wval.csv, data/raw/ed_respiratory_daily.csv (2026-07-04)
#'   - data/raw_vintage_20261021/* (25)
#'   - config/analysis_settings.yaml, config/pathogen_mapping.csv
#'
#' Output:
#'   - data/interim/vintage_20261021_*.csv
#'   - results/tables/revision/r_vintage_revisions.csv
#'   - results/tables/revision/r_vintage_revisions_by_recency.csv
#'   - results/tables/revision/r_vintage_rerun.csv
#'   - results/tables/revision/r_prospective.csv

source("src/revision_utils.R")
library(yaml)
library(lubridate)

set.seed(20261021)
B <- 2000
cfg <- read_yaml("config/analysis_settings.yaml")
ordinal_recode <- unlist(cfg$wastewater_aggregation$ordinal_recode)
pathogen_map <- read_csv("config/pathogen_mapping.csv", show_col_types = FALSE) |> filter(include_in_study)
start_date <- as.Date(cfg$study_period$start_date)
end_submitted <- as.Date(cfg$study_period$end_date)
VINTAGE_DIR <- "data/raw_vintage_20261021"

## ---- 1. Weekly series from a raw vintage (03/04/05 rules) --------------------------

build_ed_weekly <- function(path) {
  ed <- read_csv(path, show_col_types = FALSE) |>
    filter(geography != "United States") |>
    mutate(date = as.Date(date)) |>
    inner_join(pathogen_map, by = c("pathogen" = "ed_pathogen"))
  dow <- as.integer(format(ed$date, "%w"))
  ed$week_end <- ed$date + ((6 - dow) %% 7)
  ed |>
    group_by(state = geography, week_end, pathogen = standard_label) |>
    summarise(ed_percent_visits = mean(percent_visits, na.rm = TRUE),
              ed_days_observed = n(), .groups = "drop") |>
    mutate(year = epiyear(week_end), week_number = epiweek(week_end))
}

read_ww_sites <- function(path) {
  read_csv(path, show_col_types = FALSE) |>
    mutate(week_end = as.Date(week_end), ordinal_wval = unname(ordinal_recode[site_wval_category])) |>
    filter(state_territory != "Guam") |>
    inner_join(pathogen_map, by = c("pathogen_target" = "wastewater_pathogen_target"))
}

build_any_coverage <- function(ww_sites, ed_weekly, end_date) {
  ww_weekly <- ww_sites |>
    group_by(state = state_territory, week_end, pathogen = standard_label) |>
    summarise(wval = weighted.mean(ordinal_wval, w = population_served, na.rm = TRUE),
              number_reporting_sites = n_distinct(site), .groups = "drop")
  weeks <- seq(start_date, end_date, by = 7)
  grid <- expand_grid(state = union(ed_weekly$state, ww_weekly$state), week_end = weeks,
                      pathogen = pathogen_map$standard_label) |>
    left_join(ww_weekly, by = c("state", "week_end", "pathogen")) |>
    arrange(state, pathogen, week_end) |>
    group_by(state, pathogen) |>
    mutate(wval_lag0 = wval, wval_lag1 = lag(wval, 1), wval_lag2 = lag(wval, 2),
           wval_lag3 = lag(wval, 3)) |>
    ungroup()
  ed_weekly |>
    filter(week_end >= start_date, week_end <= end_date) |>
    left_join(grid, by = c("state", "week_end", "pathogen")) |>
    filter(!is.na(wval))
}

ed_old <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
any_old <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ww_sites_old <- read_ww_sites("data/raw/wastewater_wval.csv")

ed_new <- build_ed_weekly(file.path(VINTAGE_DIR, "ed_respiratory_daily.csv"))
ww_sites_new <- read_ww_sites(file.path(VINTAGE_DIR, "wastewater_wval.csv"))

## Reporting-lag trim for the new vintage, same rule as 03: last week where the
## number of states meeting >=3 sites is still >= 90% of the preceding plateau.
cov_new <- ww_sites_new |>
  group_by(state_territory, week_end, pathogen = standard_label) |>
  summarise(n_sites = n_distinct(site), .groups = "drop") |>
  group_by(week_end) |>
  summarise(n_meeting = sum(n_sites >= 3), .groups = "drop") |>
  arrange(week_end)
tail_w <- tail(cov_new$week_end, 12)
plateau <- median(cov_new$n_meeting[cov_new$week_end %in% tail(setdiff(cov_new$week_end, tail_w), 8)])
ok_w <- cov_new |> filter(week_end %in% tail_w, n_meeting >= 0.9 * plateau)
end_new <- min(max(ok_w$week_end), max(ed_new$week_end))
cat("New-vintage end date after reporting-lag trim:", as.character(end_new), "\n")

any_new <- build_any_coverage(ww_sites_new, ed_new, end_new)
write_csv(ed_new, "data/interim/vintage_20261021_ed_weekly.csv")
write_csv(any_new, "data/interim/vintage_20261021_any_coverage.csv")

## Sanity: rebuilding the OLD vintage with these functions reproduces 05's file
any_old_rebuilt <- build_any_coverage(ww_sites_old, ed_old |> select(-any_of(c("week_start"))), end_submitted)
chk <- any_old |> select(state, week_end, pathogen, wval_old = wval) |>
  inner_join(any_old_rebuilt |> select(state, week_end, pathogen, wval), by = c("state", "week_end", "pathogen"))
cat("Rebuild check (old vintage): rows", nrow(any_old), "vs", nrow(any_old_rebuilt),
    "; max |wval diff|", max(abs(chk$wval - chk$wval_old)), "\n")

## ---- 2. Revisions between vintages, submitted window only ------------------------

site_cmp <- ww_sites_old |>
  filter(week_end >= start_date, week_end <= end_submitted) |>
  select(state_territory, site, week_end, pathogen = standard_label, cat_old = ordinal_wval, raw_old = site_wval) |>
  full_join(ww_sites_new |>
              filter(week_end >= start_date, week_end <= end_submitted) |>
              select(state_territory, site, week_end, pathogen = standard_label,
                     cat_new = ordinal_wval, raw_new = site_wval),
            by = c("state_territory", "site", "week_end", "pathogen"))

state_cmp <- any_old |>
  select(state, week_end, pathogen, wval_old = wval, sites_old = number_reporting_sites) |>
  full_join(any_new |> filter(week_end <= end_submitted) |>
              select(state, week_end, pathogen, wval_new = wval, sites_new = number_reporting_sites),
            by = c("state", "week_end", "pathogen"))

ed_cmp <- ed_old |> filter(week_end >= start_date, week_end <= end_submitted) |>
  select(state, week_end, pathogen, ed_old = ed_percent_visits) |>
  inner_join(ed_new |> select(state, week_end, pathogen, ed_new = ed_percent_visits),
             by = c("state", "week_end", "pathogen"))

revisions <- bind_rows(
  site_cmp |> group_by(pathogen) |>
    summarise(level = "site-week", n_old = sum(!is.na(cat_old)), n_new = sum(!is.na(cat_new)),
              n_both = sum(!is.na(cat_old) & !is.na(cat_new)),
              pct_category_changed = mean(cat_old != cat_new, na.rm = TRUE),
              pct_moved_2plus_categories = mean(abs(cat_old - cat_new) >= 2, na.rm = TRUE),
              pct_raw_changed_gt_10pct = mean(abs(raw_new - raw_old) / pmax(raw_old, 1e-9) > 0.10, na.rm = TRUE),
              .groups = "drop"),
  state_cmp |> group_by(pathogen) |>
    summarise(level = "state-week score", n_old = sum(!is.na(wval_old)), n_new = sum(!is.na(wval_new)),
              n_both = sum(!is.na(wval_old) & !is.na(wval_new)),
              mean_abs_score_change = mean(abs(wval_new - wval_old), na.rm = TRUE),
              pct_score_changed_ge_0.5 = mean(abs(wval_new - wval_old) >= 0.5, na.rm = TRUE),
              pct_alert_flipped = mean((wval_old >= 4) != (wval_new >= 4), na.rm = TRUE),
              corr_old_new = cor(wval_old, wval_new, use = "complete.obs"),
              pct_meeting_3_sites_changed = mean((sites_old >= 3) != (sites_new >= 3), na.rm = TRUE),
              .groups = "drop"),
  ed_cmp |> group_by(pathogen) |>
    summarise(level = "state-week ED", n_both = n(),
              mean_abs_ed_change = mean(abs(ed_new - ed_old)),
              pct_ed_changed_gt_5pct = mean(abs(ed_new - ed_old) / pmax(ed_old, 1e-9) > 0.05),
              corr_old_new = cor(ed_old, ed_new), .groups = "drop")
)
write_csv(revisions, "results/tables/revision/r_vintage_revisions.csv")
cat("\n--- Revisions between the 2026-07-04 and 2026-10-21 vintages (submitted window) ---\n")
print(as.data.frame(revisions))

by_recency <- state_cmp |>
  filter(!is.na(wval_old), !is.na(wval_new)) |>
  mutate(weeks_before_first_download = as.integer((as.Date("2026-07-04") - week_end) / 7),
         recency = cut(weeks_before_first_download, c(-Inf, 4, 12, 52, Inf),
                       labels = c("<=4 wk", "5-12 wk", "13-52 wk", ">52 wk"))) |>
  group_by(pathogen, recency) |>
  summarise(n = n(), mean_abs_score_change = mean(abs(wval_new - wval_old)),
            pct_alert_flipped = mean((wval_old >= 4) != (wval_new >= 4)), .groups = "drop")
write_csv(by_recency, "results/tables/revision/r_vintage_revisions_by_recency.csv")
cat("\n--- State-week score revisions by how recent the week was on 2026-07-04 ---\n")
print(as.data.frame(by_recency))

## ---- 3. Rerun on the revised vintage, submitted window and split ---------------------

d_new_window <- build_growth_data(any_new |> filter(week_end <= end_submitted), ed_new)
rerun <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
    fe <- fit_eval(model_frame(d_new_window, pathogen, lag_weeks), baseline = baseline)
    bind_cols(tibble(vintage = "2026-10-21", pathogen, lag_weeks, baseline),
              point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 6)))
  })
write_csv(rerun, "results/tables/revision/r_vintage_rerun.csv")
cat("\n--- Main comparison rerun on the revised (2026-10-21) vintage ---\n")
print(as.data.frame(rerun |> transmute(pathogen, lag_weeks, baseline, n_test,
                                       auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- 4. Prospective check on never-analysed weeks -------------------------------------
## Train = all weeks through 2026-06-13 (thresholds re-estimated on that
## period); test = weeks after 2026-06-13 through the trimmed end of the new
## vintage. Same model specifications as the main analysis.

d_prosp <- build_growth_data(any_new, ed_new, split_date = end_submitted)
prospective <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
    fe <- fit_eval(model_frame(d_prosp, pathogen, lag_weeks), baseline = baseline,
                   split_date = end_submitted)
    if (sum(fe$y) < 5) {
      return(tibble(pathogen, lag_weeks, baseline, n_test = fe$n_test, n_events = sum(fe$y)))
    }
    bind_cols(tibble(pathogen, lag_weeks, baseline,
                     test_first_week = min(fe$test$week_end), test_last_week = max(fe$test$week_end)),
              point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 4)))
  })
write_csv(prospective, "results/tables/revision/r_prospective.csv")
cat("\n--- Prospective check: weeks after 2026-06-13 (block bootstrap L = 4) ---\n")
print(as.data.frame(prospective |> transmute(pathogen, lag_weeks, baseline, n_test, n_events,
                                             auc_base = round(auc_base, 3),
                                             auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))
