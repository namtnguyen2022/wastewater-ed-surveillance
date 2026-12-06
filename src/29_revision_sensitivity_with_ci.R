#' 29_revision_sensitivity_with_ci.R
#'
#' Purpose:
#'   Supplement analyses requested in review, all with block-bootstrap CIs
#'   (L = 6) and both baselines:
#'     1. One-at-a-time sensitivity scenarios from 20 (BN 3): 2-week window,
#'        90th percentile, >=1 / >=5 sites. The 90th-percentile scenario is
#'        also run with harmonic seasonality, because with week-of-year FE 889
#'        of 2,027 RSV holdout rows are unscorable (23_revision_diagnostics.R).
#'     2. Binary wastewater alert (score >= 4) in place of the continuous
#'        score (BN 6).
#'     3. The static high-burden outcome from 16 (BN 6): ED percent visits
#'        above the state's training 75th percentile, with the lagged
#'        high-burden indicator as the original baseline.
#'     4. Wastewater coefficients (odds ratio per category) by baseline, to show
#'        the direction of the association the models use.
#'     5. Post hoc (specified 2026-10-21 AFTER the rich-baseline results were
#'        seen): wastewater level plus its 1- and 3-week changes, so wastewater
#'        gets trend terms comparable to the rich ED baseline.
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv
#'   - data/interim/ed_weekly.csv
#'
#' Output:
#'   - results/tables/revision/r_sensitivity_ci.csv
#'   - results/tables/revision/r_static_outcome_ci.csv
#'   - results/tables/revision/r_wastewater_coefficients.csv
#'   - results/tables/revision/r_wastewater_trend_posthoc.csv

source("src/revision_utils.R")

set.seed(20261021)
B <- 2000

any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)

run_cell <- function(d, pathogen, lag_weeks, baseline, exposure = "wval_continuous", season = "fe") {
  fe <- fit_eval(model_frame(d, pathogen, lag_weeks), baseline = baseline, exposure = exposure,
                 season = season)
  bind_cols(tibble(pathogen, lag_weeks, baseline, exposure, season,
                   n_test_unscorable = fe$n_test_unscorable),
            point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 6)))
}

## ---- 1-2. Sensitivity scenarios and binary exposure ------------------------------------

scenarios <- tribble(
  ~scenario,                    ~growth_window, ~growth_pctile, ~min_sites, ~exposure,          ~season,
  "Primary",                    3,              75,             3,          "wval_continuous", "fe",
  "Binary alert (score >= 4)",  3,              75,             3,          "wval_alert",      "fe",
  "2-week growth window",       2,              75,             3,          "wval_continuous", "fe",
  "90th percentile",            3,              90,             3,          "wval_continuous", "fe",
  "90th percentile, harmonic",  3,              90,             3,          "wval_continuous", "harmonic",
  ">=1 site",                   3,              75,             1,          "wval_continuous", "fe",
  ">=5 sites",                  3,              75,             5,          "wval_continuous", "fe"
)

sens <- purrr::pmap_dfr(scenarios, function(scenario, growth_window, growth_pctile, min_sites, exposure, season) {
  d <- build_growth_data(any_cov, ed_weekly, growth_window = growth_window,
                         growth_pctile = growth_pctile, min_sites = min_sites)
  tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
    purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
      run_cell(d, pathogen, lag_weeks, baseline, exposure, season) |> mutate(scenario = scenario, .before = 1)
    })
})

write_csv(sens, "results/tables/revision/r_sensitivity_ci.csv")
cat("--- Sensitivity scenarios, AUC gain (block bootstrap L = 6) ---\n")
print(as.data.frame(sens |>
  transmute(scenario, pathogen, lag_weeks, baseline, n_test, events = n_events,
            auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
            auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))

## ---- 3. Static high-burden outcome ------------------------------------------------------
## Same construction as 16: threshold = 75th percentile of ED percent visits
## among >=3-site training rows; baseline indicator = ED above that threshold
## at t-k. The rich-baseline ED features (level and changes at t-k) are reused
## as-is. Columns are renamed into the growth-outcome slots so model_frame /
## fit_eval run unchanged.

d_growth <- build_growth_data(any_cov, ed_weekly)
static_thr <- d_growth |>
  filter(week_end <= SPLIT_DATE) |>
  group_by(state, pathogen) |>
  summarise(ed_p75 = quantile(ed_percent_visits, 0.75, na.rm = TRUE), .groups = "drop")
d_static <- d_growth |>
  left_join(static_thr, by = c("state", "pathogen")) |>
  filter(!is.na(ed_p75)) |>
  mutate(rising_t = as.integer(ed_percent_visits > ed_p75),
         rising_prior1 = as.integer(ed_lvl_lag1 > ed_p75),
         rising_prior2 = as.integer(ed_lvl_lag2 > ed_p75),
         rising_prior3 = as.integer(ed_lvl_lag3 > ed_p75))

static <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich"),
                             exposure = c("wval_continuous", "wval_alert")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline, exposure) {
    run_cell(d_static, pathogen, lag_weeks, baseline, exposure)
  })

write_csv(static, "results/tables/revision/r_static_outcome_ci.csv")
cat("\n--- Static high-burden outcome, AUC gain (block bootstrap L = 6) ---\n")
print(as.data.frame(static |>
  transmute(pathogen, lag_weeks, baseline, exposure, n_test, events = n_events,
            auc_base = round(auc_base, 3), auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- 4. Wastewater coefficients ---------------------------------------------------------

coefs <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3, baseline = c("original", "rich")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
    fe <- fit_eval(model_frame(d_growth, pathogen, lag_weeks), baseline = baseline)
    ct <- summary(fe$m_comb, cluster = ~state)$coeftable
    tibble(pathogen, lag_weeks, baseline,
           or_per_category = exp(ct["wval_continuous", 1]),
           or_lo = exp(ct["wval_continuous", 1] - 1.96 * ct["wval_continuous", 2]),
           or_hi = exp(ct["wval_continuous", 1] + 1.96 * ct["wval_continuous", 2]),
           p_value = ct["wval_continuous", 4])
  })

write_csv(coefs, "results/tables/revision/r_wastewater_coefficients.csv")
cat("\n--- Wastewater odds ratio per category (state-clustered SE, training data) ---\n")
print(as.data.frame(coefs |> mutate(across(c(or_per_category, or_lo, or_hi), ~ round(.x, 2)),
                                    p_value = signif(p_value, 2))))

## ---- 5. Post hoc: wastewater level + trend vs the rich ED baseline --------------------

ww_lookup <- any_cov |> select(state, pathogen, week_end, wval)
add_ww_trend <- function(sub, k) {
  sub |>
    mutate(.wk = week_end) |>
    left_join(ww_lookup |> rename(.w1 = wval) |> mutate(week_end = week_end + 7 * (k + 1)),
              by = c("state", "pathogen", ".wk" = "week_end")) |>
    left_join(ww_lookup |> rename(.w3 = wval) |> mutate(week_end = week_end + 7 * (k + 3)),
              by = c("state", "pathogen", ".wk" = "week_end"))
}

posthoc <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks) {
    pth <- pathogen
    base_rows <- d_growth |> filter(pathogen == pth) |> add_ww_trend(lag_weeks)
    sub_all <- model_frame(base_rows, pth, lag_weeks) |>
      bind_cols(base_rows |>
                  filter(complete.cases(across(c(rising_t, paste0("wval_lag", lag_weeks),
                                                 paste0("rising_prior", lag_weeks),
                                                 paste0("ed_d3_lag", lag_weeks), paste0("ed_d1_lag", lag_weeks),
                                                 paste0("ed_d2_lag", lag_weeks), paste0("ed_lvl_lag", lag_weeks),
                                                 paste0("wval_high_lag", lag_weeks))))) |>
                  transmute(.ww_k = .data[[paste0("wval_lag", lag_weeks)]], .w1, .w3)) |>
      mutate(ww_d1 = .ww_k - .w1, ww_d3 = .ww_k - .w3) |>
      filter(!is.na(ww_d1), !is.na(ww_d3)) |>
      select(-.ww_k, -.w1, -.w3)
    purrr::map_dfr(c("wval_continuous", "wval_continuous + ww_d1 + ww_d3"), function(ex) {
      fe <- fit_eval(sub_all, baseline = "rich", exposure = ex)
      bind_cols(tibble(pathogen = pth, lag_weeks, baseline = "rich", exposure = ex),
                point_metrics(fe), boot_gain_ci(fe, boot_indices(fe$test, B, "block", L = 6)))
    })
  })

write_csv(posthoc, "results/tables/revision/r_wastewater_trend_posthoc.csv")
cat("\n--- POST HOC: rich ED baseline + wastewater level, vs + level and 1-/3-week changes ---\n")
print(as.data.frame(posthoc |>
  transmute(pathogen, lag_weeks, exposure, n_test, auc_base = round(auc_base, 3),
            auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
            auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))
