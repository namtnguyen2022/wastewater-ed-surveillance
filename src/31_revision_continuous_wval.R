#' 31_revision_continuous_wval.R
#'
#' Purpose:
#'   Implements manuscript/revision/prespec_continuous_wval_20261021.md
#'   (written before this script was run): does the continuous site WVAL
#'   value, which the public 5-level category discards, add out-of-sample
#'   information beyond the ED-trend baseline? Exposure = population-weighted
#'   state-week mean of log1p(site WVAL winsorized at the training-period 99th
#'   percentile). Decision rule is in the plan file.
#'
#' Input:
#'   - data/raw/wastewater_wval.csv (2026-07-04 vintage)
#'   - data/raw_vintage_20261021/wastewater_wval.csv, data/interim/vintage_20261021_* (26)
#'   - data/interim/state_week_pathogen_any_coverage.csv, data/interim/ed_weekly.csv
#'
#' Output:
#'   - results/tables/revision/r_continuous_wval_floor.csv
#'   - results/tables/revision/r_continuous_wval.csv
#'   - results/tables/revision/r_continuous_wval_rolling_vintage.csv

source("src/revision_utils.R")

set.seed(20261021)
B <- 2000
pathogen_map <- read_csv("config/pathogen_mapping.csv", show_col_types = FALSE) |> filter(include_in_study)

read_sites <- function(path) {
  read_csv(path, show_col_types = FALSE) |>
    mutate(week_end = as.Date(week_end)) |>
    filter(state_territory != "Guam") |>
    inner_join(pathogen_map, by = c("pathogen_target" = "wastewater_pathogen_target")) |>
    transmute(state = state_territory, site, week_end, pathogen = standard_label,
              population_served, site_wval)
}

## State-week continuous score; winsorization cap from the given training period
continuous_series <- function(sites, train_end) {
  caps <- sites |> filter(week_end <= train_end) |>
    group_by(pathogen) |> summarise(cap = quantile(site_wval, 0.99), .groups = "drop")
  sites |>
    left_join(caps, by = "pathogen") |>
    mutate(v = log1p(pmin(site_wval, cap))) |>
    group_by(state, pathogen, week_end) |>
    summarise(wcont = weighted.mean(v, w = population_served), .groups = "drop")
}

## Add continuous score at t-k and its 1-/3-week changes to a model frame
add_continuous <- function(sub, series, pth, k) {
  s <- series |> filter(pathogen == pth) |> select(state, week_end, wcont)
  shift <- function(j, nm) s |> mutate(week_end = week_end + 7 * j) |> rename(!!nm := wcont)
  sub |>
    mutate(.st = as.character(state)) |>
    left_join(shift(k, "wc_k"), by = c(".st" = "state", "week_end")) |>
    left_join(shift(k + 1, "wc_k1"), by = c(".st" = "state", "week_end")) |>
    left_join(shift(k + 3, "wc_k3"), by = c(".st" = "state", "week_end")) |>
    mutate(wc_d1 = wc_k - wc_k1, wc_d3 = wc_k - wc_k3) |>
    filter(!is.na(wc_k), !is.na(wc_d1), !is.na(wc_d3)) |>
    select(-.st, -wc_k1, -wc_k3)
}

run_set <- function(d, series, split_date, test_end = as.Date("2100-01-01"), comparisons, label) {
  tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, comparison = names(comparisons)) |>
    purrr::pmap_dfr(function(pathogen, lag_weeks, comparison) {
      sub <- add_continuous(model_frame(d, pathogen, lag_weeks), series, pathogen, lag_weeks)
      cfg <- comparisons[[comparison]]
      fe <- fit_eval(sub, baseline = cfg$baseline, exposure = cfg$exposure,
                     split_date = split_date, test_end = test_end)
      bind_cols(tibble(set = label, pathogen, lag_weeks, comparison),
                point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 6)))
    })
}

## ---- Floor check (exposure only) ---------------------------------------------------

sites_old <- read_sites("data/raw/wastewater_wval.csv")
floor_tab <- sites_old |>
  filter(week_end >= as.Date("2022-10-01"), week_end <= as.Date("2026-06-13")) |>
  group_by(pathogen) |>
  summarise(site_weeks = n(), pct_at_floor_1 = mean(site_wval == 1), pct_below_1 = mean(site_wval < 1),
            .groups = "drop")
write_csv(floor_tab, "results/tables/revision/r_continuous_wval_floor.csv")
print(as.data.frame(floor_tab))

## ---- Primary + secondary, 2026-07-04 vintage, submitted holdout ------------------------

any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
d <- build_growth_data(any_cov, ed_weekly)
series_old <- continuous_series(sites_old, SPLIT_DATE)

comparisons <- list(
  "Primary: ED-trend + continuous"            = list(baseline = "rich", exposure = "wc_k"),
  "Secondary A: ED-trend + continuous + trend" = list(baseline = "rich", exposure = "wc_k + wc_d1 + wc_d3"),
  "Secondary B: original + continuous"        = list(baseline = "original", exposure = "wc_k"),
  "Reference: ED-trend + categorical"         = list(baseline = "rich", exposure = "wval_continuous")
)

main <- run_set(d, series_old, SPLIT_DATE, comparisons = comparisons, label = "2026-07-04 vintage, holdout 2025-26")
write_csv(main, "results/tables/revision/r_continuous_wval.csv")
cat("\n--- Continuous site WVAL (prespecified), holdout July 2025 - June 2026 ---\n")
print(as.data.frame(main |> transmute(pathogen, lag_weeks, comparison, n_test, auc_base = round(auc_base, 3),
                                      auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
                                      auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))

## ---- Rolling-origin folds and the 2026-10-21 vintage (primary exposure) -----------------

primary_only <- comparisons["Primary: ED-trend + continuous"]
folds <- tibble(fold = 1:3, origin = as.Date(c("2023-07-15", "2024-07-13", "2025-07-12")),
                test_end = as.Date(c("2024-07-13", "2025-07-12", "2026-06-13")))
rolling <- purrr::pmap_dfr(folds, function(fold, origin, test_end) {
  run_set(build_growth_data(any_cov, ed_weekly, split_date = origin), continuous_series(sites_old, origin),
          origin, test_end, primary_only, paste("rolling fold", fold))
})

any_new <- read_csv("data/interim/vintage_20261021_any_coverage.csv", show_col_types = FALSE)
ed_new  <- read_csv("data/interim/vintage_20261021_ed_weekly.csv", show_col_types = FALSE)
sites_new <- read_sites("data/raw_vintage_20261021/wastewater_wval.csv")
vintage <- run_set(build_growth_data(any_new |> filter(week_end <= as.Date("2026-06-13")), ed_new),
                   continuous_series(sites_new, SPLIT_DATE), SPLIT_DATE,
                   comparisons = primary_only, label = "2026-10-21 vintage, holdout 2025-26")

rv <- bind_rows(rolling, vintage)
write_csv(rv, "results/tables/revision/r_continuous_wval_rolling_vintage.csv")
cat("\n--- Primary exposure: rolling-origin folds and revised vintage ---\n")
print(as.data.frame(rv |> transmute(set, pathogen, lag_weeks, n_test,
                                    auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- Decision rule (from the plan) --------------------------------------------------------

decision <- main |>
  filter(comparison == "Primary: ED-trend + continuous") |>
  select(pathogen, lag_weeks, auc_gain, auc_gain_lo) |>
  left_join(rolling |> group_by(pathogen, lag_weeks) |> summarise(folds_positive = sum(auc_gain > 0), .groups = "drop"),
            by = c("pathogen", "lag_weeks")) |>
  mutate(meets_rule = auc_gain >= 0.01 & auc_gain_lo > 0 & folds_positive >= 2)
cat("\n--- Prespecified decision rule ---\n")
print(as.data.frame(decision))
cat("Any pathogen-horizon meeting the rule:", any(decision$meets_rule), "\n")
