#' 03_wastewater_coverage.R
#'
#' Purpose:
#'   Quantify wastewater site density per state-week-pathogen to justify (a)
#'   the primary vs. sensitivity site-count coverage thresholds and (b) an
#'   end-of-window trim for reporting lag. Also produces the cleaned,
#'   population-weighted weekly wastewater series used downstream.
#'
#' Input:
#'   - data/raw/wastewater_wval.csv
#'   - config/analysis_settings.yaml
#'
#' Output:
#'   - data/interim/wastewater_weekly.csv
#'   - data/interim/wastewater_coverage_by_state_week.csv
#'   - results/tables/wastewater_coverage_summary_by_week.csv
#'   - results/figures/wastewater_state_coverage_over_time.png

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(yaml)

cfg <- read_yaml("config/analysis_settings.yaml")
thresholds <- cfg$coverage$sensitivity_min_sites_per_state_week
ordinal_recode <- unlist(cfg$wastewater_aggregation$ordinal_recode)

ww <- read_csv("data/raw/wastewater_wval.csv", show_col_types = FALSE) |>
  mutate(
    week_end = as.Date(week_end),
    # site_wval (raw) is not used: CDC's field dictionary confirms its
    # cut-offs are pathogen-specific, and it is heavily right-skewed with
    # genuine extreme outliers for Influenza A/RSV (up to ~10^11), which
    # blow up a population-weighted mean. site_wval_category is CDC's own
    # ordinal, pathogen-normalized bucketing - recoded 1-5 here instead.
    # See reports/coverage_decision_memo.md.
    ordinal_wval = unname(ordinal_recode[site_wval_category])
  ) |>
  filter(state_territory != "Guam")   # no ED counterpart; see reports/inspection_report.md

## ---- 1. Site density per state-week-pathogen ------------------------------

coverage_by_state_week <- ww |>
  group_by(state = state_territory, week_end, pathogen = pathogen_target) |>
  summarise(number_reporting_sites = n_distinct(site), .groups = "drop")

write_csv(coverage_by_state_week, "data/interim/wastewater_coverage_by_state_week.csv")

## ---- 2. Cleaned, population-weighted weekly wastewater series ------------
## wval is the population-weighted mean of the 1-5 ordinal WVAL category,
## not the raw site_wval (see note above).

wastewater_weekly <- ww |>
  group_by(state = state_territory, week_end, pathogen = pathogen_target) |>
  summarise(
    wval = weighted.mean(ordinal_wval, w = population_served, na.rm = TRUE),
    number_reporting_sites = n_distinct(site),
    .groups = "drop"
  )

write_csv(wastewater_weekly, "data/interim/wastewater_weekly.csv")

## ---- 3. Coverage summary by week, across thresholds -----------------------
## For each week x pathogen: how many of the 51 states (50 + DC) meet each
## candidate minimum-site threshold.

n_units <- n_distinct(coverage_by_state_week$state)  # expect 51

base_summary <- coverage_by_state_week |>
  group_by(week_end, pathogen) |>
  summarise(n_states_reporting = n(), .groups = "drop")

threshold_cols <- purrr::map(thresholds, function(t) {
  coverage_by_state_week |>
    filter(number_reporting_sites >= t) |>
    count(week_end, pathogen, name = paste0("n_states_meeting_", t, "_sites"))
})

coverage_summary_by_week <- purrr::reduce(
  threshold_cols, full_join, by = c("week_end", "pathogen"), .init = base_summary
) |>
  mutate(across(starts_with("n_states_meeting_"), ~ tidyr::replace_na(.x, 0))) |>
  mutate(across(starts_with("n_states_meeting_"),
                ~ .x / n_units, .names = "pct_{.col}")) |>
  arrange(pathogen, week_end)

write_csv(coverage_summary_by_week, "results/tables/wastewater_coverage_summary_by_week.csv")

## ---- 4. Overall retained-state-week % per threshold, by pathogen ---------
## The headline number for picking the primary threshold.

threshold_pct_overall <- coverage_by_state_week |>
  group_by(pathogen) |>
  summarise(
    n_state_weeks = n(),
    !!!purrr::set_names(
      purrr::map(thresholds, ~ rlang::expr(mean(number_reporting_sites >= !!.x))),
      paste0("pct_state_weeks_meeting_", thresholds, "_sites")
    ),
    .groups = "drop"
  )

cat("\n--- % of ALL state-weeks meeting each site threshold, by pathogen ---\n")
print(as.data.frame(threshold_pct_overall))

## ---- 5. Reporting-lag trim: find where the trailing weeks fall off -------
## Use n_states_meeting the PRIMARY threshold, national total across
## pathogens, as the signal. Compare each of the last 12 weeks to the median
## of the 8 weeks before that 12-week tail (the "stable plateau").

primary_col <- paste0("n_states_meeting_", cfg$coverage$primary_min_sites_per_state_week, "_sites")

weekly_total <- coverage_summary_by_week |>
  group_by(week_end) |>
  summarise(n_meeting_primary = sum(.data[[primary_col]]), .groups = "drop") |>
  arrange(week_end)

all_weeks <- weekly_total$week_end
tail_weeks <- tail(all_weeks, 12)
plateau_weeks <- all_weeks[!(all_weeks %in% tail_weeks)] |> tail(8)
plateau_value <- median(weekly_total$n_meeting_primary[weekly_total$week_end %in% plateau_weeks])

trim_check <- weekly_total |>
  filter(week_end %in% tail_weeks) |>
  mutate(pct_of_plateau = n_meeting_primary / plateau_value)

cat("\n--- Trailing 12 weeks vs. prior 8-week plateau (", plateau_value, "states meeting threshold) ---\n")
print(as.data.frame(trim_check))

# First week (scanning from the end backward) that's still >= 90% of plateau
ok_weeks <- trim_check |> filter(pct_of_plateau >= 0.90) |> arrange(desc(week_end))
recommended_end_date <- if (nrow(ok_weeks) > 0) max(ok_weeks$week_end) else min(plateau_weeks)
cat("\nRecommended study end_date (last week before reporting-lag drop-off):",
    as.character(recommended_end_date), "\n")

## ---- 6. Figure: state coverage over time, by pathogen ---------------------

fig_data <- coverage_summary_by_week |>
  select(week_end, pathogen, all_of(primary_col)) |>
  rename(n_states_meeting_primary = !!primary_col)

p <- ggplot(fig_data, aes(x = week_end, y = n_states_meeting_primary, color = pathogen)) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = as.numeric(recommended_end_date), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = n_units, linetype = "dotted", color = "grey60") +
  labs(
    title = "States meeting primary wastewater coverage threshold, by week",
    subtitle = paste0(">=", cfg$coverage$primary_min_sites_per_state_week,
                       " sites/state-week; dashed line = recommended study end date"),
    x = "Week ending", y = paste0("# states (of ", n_units, ") meeting threshold"),
    color = "Pathogen"
  ) +
  theme_minimal()

ggsave("results/figures/wastewater_state_coverage_over_time.png", p, width = 9, height = 5.5, dpi = 300, bg = "white")
