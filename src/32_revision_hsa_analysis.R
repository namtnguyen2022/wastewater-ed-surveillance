#' 32_revision_hsa_analysis.R
#'
#' Purpose:
#'   Implements manuscript/revision/prespec_hsa_analysis_20261021.md (written
#'   before this script was run): does wastewater add short-term warning of
#'   rising ED visits at the Health Service Area (HSA) level, where ED trends
#'   are noisier than at the state level? Same outcome, baselines, models,
#'   split, and bootstrap as the state analysis, with HSA in place of state.
#'   The HSA plays the role of `state` in revision_utils.R (unit fixed effect,
#'   threshold unit, bootstrap row bookkeeping).
#'
#' Input:
#'   - data/raw_vintage_20261021/ed_hsa_weekly.csv (NSSP rdmq-nq56)
#'   - data/raw_vintage_20261021/wastewater_wval.csv
#'   - config/analysis_settings.yaml, config/pathogen_mapping.csv
#'
#' Output:
#'   - data/interim/hsa_site_map.csv
#'   - results/tables/revision/r_hsa_main.csv
#'   - results/tables/revision/r_hsa_corroboration.csv
#'   - results/tables/revision/r_hsa_sample.csv

source("src/revision_utils.R")
library(yaml)
library(lubridate)

set.seed(20261021)
B <- 2000
cfg <- read_yaml("config/analysis_settings.yaml")
ordinal_recode <- unlist(cfg$wastewater_aggregation$ordinal_recode)
pathogen_map <- read_csv("config/pathogen_mapping.csv", show_col_types = FALSE) |> filter(include_in_study)
START <- as.Date("2022-10-01")
END_WINDOW <- as.Date("2026-06-13")
END_PROSP <- as.Date("2026-09-12")   # trimmed end of the 2026-10-21 vintage (26)

## ---- HSA ED series (one row per HSA-week, complete weekly grid) ----------------------

hsa_raw <- read_csv("data/raw_vintage_20261021/ed_hsa_weekly.csv", show_col_types = FALSE) |>
  mutate(week_end = as.Date(week_end)) |>
  filter(trend_source == "HSA")

ed_hsa <- hsa_raw |>
  distinct(hsa_nci_id, week_end, .keep_all = TRUE) |>
  transmute(state = as.character(hsa_nci_id), week_end,
            `COVID-19` = percent_visits_covid, `Influenza A` = percent_visits_influenza,
            RSV = percent_visits_rsv) |>
  pivot_longer(c(`COVID-19`, `Influenza A`, RSV), names_to = "pathogen", values_to = "ed_percent_visits") |>
  complete(state, pathogen, week_end = seq(min(week_end), max(week_end), by = 7)) |>
  arrange(state, pathogen, week_end)

## ---- Site -> HSA map (single-HSA sites) ----------------------------------------------

norm_county <- function(x) {
  x <- tolower(x)
  x <- gsub("^saint |^st\\.? ", "st ", x)
  x <- gsub(" (city and borough|borough|census area|municipality|parish|county)$", "", x)
  gsub("[^a-z]", "", x)
}
county_hsa <- hsa_raw |>
  distinct(geography, county, hsa_nci_id) |>
  mutate(key = norm_county(county))

ww <- read_csv("data/raw_vintage_20261021/wastewater_wval.csv", show_col_types = FALSE) |>
  mutate(week_end = as.Date(week_end), score = unname(ordinal_recode[site_wval_category])) |>
  inner_join(pathogen_map, by = c("pathogen_target" = "wastewater_pathogen_target"))

site_hsa <- ww |>
  distinct(state_territory, site, counties_served) |>
  mutate(cty = strsplit(counties_served, ",[[:space:]]*")) |>
  unnest(cty) |>
  mutate(key = norm_county(cty)) |>
  left_join(county_hsa |> distinct(geography, key, hsa_nci_id),
            by = c("state_territory" = "geography", "key"), relationship = "many-to-many") |>
  group_by(state_territory, site) |>
  summarise(n_unmatched = sum(is.na(hsa_nci_id)), n_hsa = n_distinct(hsa_nci_id, na.rm = TRUE),
            hsa_nci_id = first(na.omit(hsa_nci_id)), .groups = "drop")
write_csv(site_hsa, "data/interim/hsa_site_map.csv")
single <- site_hsa |> filter(n_hsa == 1, n_unmatched == 0)
cat("Sites:", nrow(site_hsa), " single-HSA, fully matched:", nrow(single),
    " HSAs covered:", n_distinct(single$hsa_nci_id), "\n")

## ---- HSA-week wastewater score + lags on a complete grid --------------------------------

ww_hsa <- ww |>
  inner_join(single |> select(state_territory, site, hsa_nci_id), by = c("state_territory", "site")) |>
  group_by(state = as.character(hsa_nci_id), week_end, pathogen = standard_label) |>
  summarise(wval = weighted.mean(score, w = population_served), number_reporting_sites = n_distinct(site),
            .groups = "drop")

base_hsa <- ww_hsa |>
  complete(nesting(state, pathogen), week_end = seq(START, END_PROSP, by = 7)) |>
  filter(week_end >= START, week_end <= END_PROSP) |>
  arrange(state, pathogen, week_end) |>
  group_by(state, pathogen) |>
  mutate(wval_lag1 = lag(wval, 1), wval_lag2 = lag(wval, 2), wval_lag3 = lag(wval, 3)) |>
  ungroup() |>
  filter(!is.na(wval)) |>
  left_join(ed_hsa |> select(state, pathogen, week_end, ed_percent_visits), by = c("state", "pathogen", "week_end")) |>
  filter(!is.na(ed_percent_visits)) |>
  mutate(week_number = epiweek(week_end))

## Inclusion: >=52 training weeks with a defined outcome and wastewater score
eligible_units <- function(d, split_date) {
  d |> filter(week_end <= split_date, !is.na(rising_t)) |>
    count(state, pathogen, name = "n_train_weeks") |>
    filter(n_train_weeks >= 52) |> select(state, pathogen)
}

prep <- function(split_date, end_date, min_sites = 1) {
  d <- build_growth_data(base_hsa |> filter(week_end <= end_date), ed_hsa, min_sites = min_sites,
                         split_date = split_date)
  d |> semi_join(eligible_units(d, split_date), by = c("state", "pathogen"))
}

run <- function(d, split_date, test_end, label, L = 6) {
  tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
    purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
      fe <- fit_eval(model_frame(d, pathogen, lag_weeks), baseline = baseline,
                     split_date = split_date, test_end = test_end)
      if (sum(fe$y) < 20) {
        return(tibble(set = label, pathogen, lag_weeks, baseline, n_test = fe$n_test, n_events = sum(fe$y)))
      }
      bind_cols(tibble(set = label, pathogen, lag_weeks, baseline,
                       n_units_test = n_distinct(fe$test$state), n_test_unscorable = fe$n_test_unscorable),
                point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = L)))
    })
}

## ---- Primary: holdout July 2025 - June 2026 ------------------------------------------------

d_main <- prep(SPLIT_DATE, END_WINDOW)
sample_tab <- d_main |>
  filter(!is.na(rising_t)) |>
  mutate(period = ifelse(week_end <= SPLIT_DATE, "train", "holdout")) |>
  group_by(pathogen, period) |>
  summarise(n_hsas = n_distinct(state), hsa_weeks = n(), events = sum(rising_t),
            pct_ge2_sites = mean(number_reporting_sites >= 2), median_threshold = median(growth_p),
            .groups = "drop")
write_csv(sample_tab, "results/tables/revision/r_hsa_sample.csv")
cat("--- HSA sample ---\n"); print(as.data.frame(sample_tab))

main <- bind_rows(
  run(d_main, SPLIT_DATE, END_WINDOW, "Primary: >=1 site, holdout 2025-26"),
  run(prep(SPLIT_DATE, END_WINDOW, min_sites = 2), SPLIT_DATE, END_WINDOW, "Sensitivity: >=2 sites, holdout 2025-26")
)
write_csv(main, "results/tables/revision/r_hsa_main.csv")
cat("\n--- HSA-level AUC gain from wastewater (block bootstrap L = 6) ---\n")
print(as.data.frame(main |> transmute(set, pathogen, lag_weeks, baseline, n_units_test, n_test, n_events,
                                      auc_base = round(auc_base, 3),
                                      auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
                                      auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))

## ---- Corroboration periods -------------------------------------------------------------------

corr <- bind_rows(
  run(prep(as.Date("2024-07-13"), as.Date("2025-07-12")), as.Date("2024-07-13"), as.Date("2025-07-12"),
      "2024-25 season"),
  run(prep(END_WINDOW, END_PROSP), END_WINDOW, END_PROSP, "June-September 2026", L = 4)
)
write_csv(corr, "results/tables/revision/r_hsa_corroboration.csv")
cat("\n--- Corroboration periods ---\n")
print(as.data.frame(corr |> transmute(set, pathogen, lag_weeks, baseline, n_test, n_events,
                                      auc_base = round(auc_base, 3),
                                      auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- Decision rule (from the plan) ------------------------------------------------------------

decision <- main |>
  filter(set == "Primary: >=1 site, holdout 2025-26", baseline == "rich") |>
  select(pathogen, lag_weeks, auc_gain, auc_gain_lo) |>
  left_join(corr |> filter(set == "2024-25 season", baseline == "rich") |>
              select(pathogen, lag_weeks, gain_2024_25 = auc_gain), by = c("pathogen", "lag_weeks")) |>
  mutate(meets_rule = auc_gain >= 0.01 & auc_gain_lo > 0 & gain_2024_25 > 0)
cat("\n--- Prespecified decision rule (ED-trend baseline) ---\n")
print(as.data.frame(decision))
cat("Any pathogen-horizon meeting the rule:", any(decision$meets_rule), "\n")
