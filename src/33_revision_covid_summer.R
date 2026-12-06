#' 33_revision_covid_summer.R
#'
#' Purpose:
#'   Implements manuscript/revision/prespec_covid_summer_20261021.md (written
#'   before this script was run): does the June-September 2026 COVID-19 result
#'   (wastewater adding discrimination beyond the ED-trend baseline during a
#'   summer wave) replicate in the summer 2024 and summer 2025 test weeks?
#'   Models are the same fitted models as the main analysis (summer 2025) and
#'   rolling-origin fold 2 (summer 2024); only the evaluation rows differ.
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv, data/interim/ed_weekly.csv
#'   - HSA inputs as in 32 (re-built here by sourcing its data-prep section)
#'
#' Output:
#'   - results/tables/revision/r_covid_summer.csv

source("src/revision_utils.R")

set.seed(20261021)
B <- 2000

summers <- tibble(
  summer = c("Summer 2024", "Summer 2025"),
  split = as.Date(c("2024-07-13", "2025-07-12")),
  test_start = as.Date(c("2024-07-20", "2025-07-19")),
  test_end = as.Date(c("2024-09-28", "2025-09-27"))
)

eval_summer <- function(d, level) {
  purrr::pmap_dfr(summers, function(summer, split, test_start, test_end) {
    purrr::map_dfr(1:3, function(k) {
      fe <- fit_eval(model_frame(d(split), "COVID-19", k), baseline = "rich", split_date = split,
                     test_end = test_end)
      keep <- which(fe$test$week_end >= test_start)
      fe$test <- fe$test[keep, ]; fe$y <- fe$y[keep]
      fe$p_base <- fe$p_base[keep]; fe$p_comb <- fe$p_comb[keep]; fe$n_test <- length(keep)
      bind_cols(tibble(level, summer, lag_weeks = k, n_weeks = n_distinct(fe$test$week_end)),
                point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 4)))
    })
  })
}

## State level (2026-07-04 vintage, as in the main analysis)
any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
state_res <- eval_summer(function(split) build_growth_data(any_cov, ed_weekly, split_date = split), "State")

## HSA level: reuse 32's data preparation (everything before its model runs)
src32 <- readLines("src/32_revision_hsa_analysis.R")
eval(parse(text = src32[seq_len(grep("^## ---- Primary: holdout", src32) - 1)]))
hsa_res <- eval_summer(function(split) prep(split, split + 7 * 12), "HSA")

res <- bind_rows(state_res, hsa_res)
write_csv(res, "results/tables/revision/r_covid_summer.csv")
cat("\n--- COVID-19 summer test weeks: gain over ED-trend baseline (4-week block bootstrap) ---\n")
print(as.data.frame(res |> transmute(level, summer, lag_weeks, n_weeks, n_test, n_events,
                                     auc_base = round(auc_base, 3),
                                     auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

decision <- res |> filter(level == "State", lag_weeks %in% 2:3) |>
  group_by(summer) |> summarise(met = any(auc_gain >= 0.01 & auc_gain_lo > 0), .groups = "drop")
print(as.data.frame(decision))
cat("Hypothesis supported (both summers):", all(decision$met), "\n")
