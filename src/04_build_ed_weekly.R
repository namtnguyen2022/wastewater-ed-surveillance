#' 04_build_ed_weekly.R
#'
#' Purpose:
#'   Collapse daily NSSP ED data to weekly, aligned to the wastewater
#'   dataset's week-ending convention (Saturday, Sun-Sat window - confirmed
#'   in 01_inspect_sources.R), with pathogen names standardized via the
#'   crosswalk.
#'
#' Input:
#'   - data/raw/ed_respiratory_daily.csv
#'   - config/pathogen_mapping.csv
#'
#' Output:
#'   - data/interim/ed_weekly.csv

library(dplyr)
library(readr)
library(lubridate)

pathogen_map <- read_csv("config/pathogen_mapping.csv", show_col_types = FALSE) |>
  filter(include_in_study)

ed_daily <- read_csv("data/raw/ed_respiratory_daily.csv", show_col_types = FALSE) |>
  filter(geography != "United States") |>  # no wastewater counterpart; see inspection_report.md
  mutate(date = as.Date(date)) |>
  inner_join(pathogen_map, by = c("pathogen" = "ed_pathogen"))

## Sun-Sat week ending Saturday, to match wastewater's week_end convention.
dow <- as.integer(format(ed_daily$date, "%w"))          # 0 = Sunday, ..., 6 = Saturday
ed_daily$week_end <- ed_daily$date + ((6 - dow) %% 7)

ed_weekly <- ed_daily |>
  group_by(state = geography, week_end, pathogen = standard_label) |>
  summarise(
    ed_percent_visits = mean(percent_visits, na.rm = TRUE),
    ed_days_observed  = n(),
    .groups = "drop"
  ) |>
  mutate(
    week_start  = week_end - 6,
    year        = epiyear(week_end),
    week_number = epiweek(week_end)
  ) |>
  select(state, week_start, week_end, year, week_number, pathogen,
         ed_percent_visits, ed_days_observed) |>
  arrange(state, pathogen, week_end)

write_csv(ed_weekly, "data/interim/ed_weekly.csv")

cat("ed_weekly rows:", nrow(ed_weekly), "\n")
cat("Incomplete weeks (ed_days_observed < 7):",
    sum(ed_weekly$ed_days_observed < 7), "\n")
