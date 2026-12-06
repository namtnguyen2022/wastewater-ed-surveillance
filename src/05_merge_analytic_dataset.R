#' 05_merge_analytic_dataset.R
#'
#' Purpose:
#'   Build the final state-week-pathogen analytic file: merge ED + wastewater
#'   weekly series on a complete calendar grid (so lags reflect actual
#'   calendar weeks, not row position), apply the primary coverage
#'   threshold, and compute wval_lag0-3.
#'
#' Input:
#'   - data/interim/ed_weekly.csv
#'   - data/interim/wastewater_weekly.csv
#'   - config/pathogen_mapping.csv
#'   - config/analysis_settings.yaml
#'
#' Output:
#'   - data/processed/wastewater_ed_state_week_pathogen.csv
#'   - data/interim/pathogen_mapping_used.csv
#'   - data/interim/state_week_pathogen_any_coverage.csv (pre-threshold-filter;
#'     input to 09_sensitivity_analyses.R's threshold sweep)
#'   - results/tables/state_inclusion_summary.csv

library(dplyr)
library(readr)
library(tidyr)
library(yaml)

cfg <- read_yaml("config/analysis_settings.yaml")
start_date <- as.Date(cfg$study_period$start_date)
end_date   <- as.Date(cfg$study_period$end_date)
primary_min_sites <- cfg$coverage$primary_min_sites_per_state_week

pathogen_map <- read_csv("config/pathogen_mapping.csv", show_col_types = FALSE) |>
  filter(include_in_study)
write_csv(pathogen_map, "data/interim/pathogen_mapping_used.csv")

ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE) |>
  filter(week_end >= start_date, week_end <= end_date)

wastewater_weekly <- read_csv("data/interim/wastewater_weekly.csv", show_col_types = FALSE) |>
  inner_join(pathogen_map, by = c("pathogen" = "wastewater_pathogen_target")) |>
  transmute(state, week_end, pathogen = standard_label, wval, number_reporting_sites)

## ---- 1. Complete calendar grid: every state x week x pathogen ------------
## Guarantees wval_lagN below is a true N-calendar-week lag, not just "N rows
## back" (which would be wrong wherever a week is missing outright).

states    <- union(ed_weekly$state, wastewater_weekly$state)
weeks     <- seq(start_date, end_date, by = 7)
pathogens <- pathogen_map$standard_label

grid <- expand_grid(state = states, week_end = weeks, pathogen = pathogens)

ww_on_grid <- grid |>
  left_join(wastewater_weekly, by = c("state", "week_end", "pathogen")) |>
  arrange(state, pathogen, week_end) |>
  group_by(state, pathogen) |>
  mutate(
    wval_lag0 = wval,
    wval_lag1 = lag(wval, 1),
    wval_lag2 = lag(wval, 2),
    wval_lag3 = lag(wval, 3)
  ) |>
  ungroup()

## ---- 2. Join onto ED weekly, apply primary coverage threshold ------------

merged <- ed_weekly |>
  left_join(ww_on_grid, by = c("state", "week_end", "pathogen")) |>
  mutate(meets_coverage = !is.na(wval) & number_reporting_sites >= primary_min_sites)

analytic <- merged |>
  filter(meets_coverage) |>
  select(state, week_start, week_end, year, week_number, pathogen,
         ed_percent_visits, ed_days_observed, wval, number_reporting_sites,
         wval_lag0, wval_lag1, wval_lag2, wval_lag3)

write_csv(analytic, "data/processed/wastewater_ed_state_week_pathogen.csv")

## Unfiltered (any-coverage, i.e. wval not NA) version for the threshold
## sensitivity sweep in 09 - lags are unaffected by the threshold choice,
## only which current-week rows count as "included" changes per threshold.

merged |>
  filter(!is.na(wval)) |>
  select(state, week_start, week_end, year, week_number, pathogen,
         ed_percent_visits, ed_days_observed, wval, number_reporting_sites,
         wval_lag0, wval_lag1, wval_lag2, wval_lag3) |>
  write_csv("data/interim/state_week_pathogen_any_coverage.csv")

## ---- 3. State inclusion summary -------------------------------------------

state_inclusion_summary <- merged |>
  group_by(state, pathogen) |>
  summarise(
    n_weeks_in_window       = n(),
    n_weeks_any_wastewater  = sum(!is.na(wval)),
    n_weeks_meeting_threshold = sum(meets_coverage),
    pct_weeks_included      = n_weeks_meeting_threshold / n_weeks_in_window,
    .groups = "drop"
  ) |>
  arrange(pathogen, desc(pct_weeks_included))

write_csv(state_inclusion_summary, "results/tables/state_inclusion_summary.csv")

cat("Analytic dataset rows:", nrow(analytic), "\n")
cat("Rows attempted (ED weeks in window):", nrow(merged), "\n")
cat("Overall inclusion rate:", round(mean(merged$meets_coverage), 3), "\n")
cat("Inclusion rate by pathogen:\n")
print(merged |> group_by(pathogen) |> summarise(pct_included = mean(meets_coverage)))
