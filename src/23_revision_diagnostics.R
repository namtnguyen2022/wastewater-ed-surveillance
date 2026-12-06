#' 23_revision_diagnostics.R
#'
#' Purpose:
#'   Reviewer-requested checks for the JPH ms#107878 revision, before any new
#'   modelling:
#'     1. Replicate the submitted Table 1 point estimates through
#'        revision_utils.R (guards against the helpers drifting from 17/21).
#'     2. Sample flow by pathogen and period (BN 5): ED state-weeks in window ->
#'        any wastewater -> >=3 sites -> complete predictors -> dropped from
#'        training by fixest (FE groups with no variation in the outcome) ->
#'        unscorable holdout rows -> analysed rows and events.
#'     3. Why eTable 1's 90th-percentile N falls (BN 3): holdout rows dropped
#'        because their week-of-year had no training events.
#'     4. Growth thresholds on the absolute scale, and training vs holdout
#'        event rates (BN 5).
#'     5. States contributing per pathogen and period (Reviewer P, 1).
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv
#'   - data/interim/ed_weekly.csv
#'   - results/tables/growth_gain_bootstrap_ci.csv (submitted Table 1)
#'
#' Output:
#'   - results/tables/revision/r_sample_flow.csv
#'   - results/tables/revision/r_unscorable_by_threshold.csv
#'   - results/tables/revision/r_growth_thresholds.csv
#'   - results/tables/revision/r_states_by_period.csv

source("src/revision_utils.R")
dir.create("results/tables/revision", recursive = TRUE, showWarnings = FALSE)

any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
submitted <- read_csv("results/tables/growth_gain_bootstrap_ci.csv", show_col_types = FALSE)

d75 <- build_growth_data(any_cov, ed_weekly)
d90 <- build_growth_data(any_cov, ed_weekly, growth_pctile = 90)

## ---- 1. Replication check ----------------------------------------------------

repl <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks) {
    fe <- fit_eval(model_frame(d75, pathogen, lag_weeks))
    point_metrics(fe) |> mutate(pathogen = pathogen, lag_weeks = lag_weeks)
  }) |>
  left_join(submitted |> select(pathogen, lag_weeks, sub_auc_gain = auc_gain, sub_n = n_test),
            by = c("pathogen", "lag_weeks"))

cat("--- Replication of submitted Table 1 (max abs difference in AUC gain) ---\n")
print(as.data.frame(repl |> select(pathogen, lag_weeks, n_test, sub_n, auc_gain, sub_auc_gain)))
cat("max |diff|:", max(abs(repl$auc_gain - repl$sub_auc_gain)), "\n\n")

## ---- 2. Sample flow ----------------------------------------------------------

ed_in_window <- ed_weekly |>
  filter(week_end >= as.Date("2022-10-01"), week_end <= as.Date("2026-06-13"))

flow <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks) {
    pth <- pathogen
    fe <- fit_eval(model_frame(d75, pth, lag_weeks))
    e <- ed_in_window |> filter(pathogen == pth)
    a <- any_cov |> filter(pathogen == pth)
    s3 <- d75 |> filter(pathogen == pth)
    period_counts <- function(x, col = "week_end") {
      c(train = sum(x[[col]] <= SPLIT_DATE), holdout = sum(x[[col]] > SPLIT_DATE))
    }
    tibble(
      pathogen = pth, lag_weeks = lag_weeks, period = c("train", "holdout"),
      ed_state_weeks = period_counts(e),
      with_any_wastewater = period_counts(a),
      meeting_3_sites = period_counts(s3),
      events_meeting_3_sites = c(sum(s3$rising_t[s3$week_end <= SPLIT_DATE], na.rm = TRUE),
                                 sum(s3$rising_t[s3$week_end > SPLIT_DATE], na.rm = TRUE)),
      complete_predictors = c(fe$n_train_all, fe$n_test_all),
      dropped_fe_no_variation_or_unscorable = c(fe$n_train_all - fe$n_train, fe$n_test_unscorable),
      analysed = c(fe$n_train, fe$n_test),
      events_analysed = c(sum(fe$train$rising_t), sum(fe$y))
    ) |>
      mutate(event_rate_analysed = events_analysed / analysed)
  })

write_csv(flow, "results/tables/revision/r_sample_flow.csv")
cat("--- Sample flow, lag 2 shown ---\n")
print(as.data.frame(flow |> filter(lag_weeks == 2)))

## ---- 3. Unscorable holdout rows: 75th vs 90th percentile -----------------------

unscorable <- tidyr::expand_grid(pctile = c(75, 90), pathogen = PATHOGENS, lag_weeks = 1:3) |>
  purrr::pmap_dfr(function(pctile, pathogen, lag_weeks) {
    d <- if (pctile == 75) d75 else d90
    fe <- fit_eval(model_frame(d, pathogen, lag_weeks))
    dropped_weeks <- setdiff(levels(model_frame(d, pathogen, lag_weeks)$week_number),
                             levels(droplevels(fe$train$week_number)))
    tibble(pctile, pathogen, lag_weeks,
           holdout_rows = fe$n_test_all, holdout_events = fe$events_test_all,
           unscorable_rows = fe$n_test_unscorable, unscorable_events = fe$events_test_unscorable,
           analysed_rows = fe$n_test,
           weeks_of_year_dropped = paste(sort(as.integer(dropped_weeks)), collapse = " "))
  })

write_csv(unscorable, "results/tables/revision/r_unscorable_by_threshold.csv")
cat("\n--- Holdout rows lost because their week-of-year had no training events ---\n")
print(as.data.frame(unscorable |> select(-weeks_of_year_dropped)))
cat("\nRSV 90th pctile, lag 1, weeks-of-year dropped:",
    unscorable$weeks_of_year_dropped[unscorable$pctile == 90 & unscorable$pathogen == "RSV" &
                                     unscorable$lag_weeks == 1], "\n")

## ---- 4. Growth thresholds on the absolute scale --------------------------------

thr <- d75 |>
  distinct(state, pathogen, growth_p) |>
  left_join(ed_weekly |> filter(week_end <= SPLIT_DATE) |>
              group_by(state, pathogen) |>
              summarise(train_median_ed = median(ed_percent_visits, na.rm = TRUE),
                        train_p90_ed = quantile(ed_percent_visits, 0.9, na.rm = TRUE), .groups = "drop"),
            by = c("state", "pathogen")) |>
  group_by(pathogen) |>
  summarise(
    n_states = n(),
    thr_median = median(growth_p), thr_p25 = quantile(growth_p, 0.25), thr_p75 = quantile(growth_p, 0.75),
    thr_min = min(growth_p), thr_max = max(growth_p),
    n_states_thr_le_0 = sum(growth_p <= 0),
    median_ed_level = median(train_median_ed), median_ed_p90 = median(train_p90_ed),
    .groups = "drop"
  )

## Off-season "events": rapid-growth weeks where ED percent visits is below
## that state's training median (i.e. a small absolute rise from a low base)
offseason <- d75 |>
  left_join(ed_weekly |> filter(week_end <= SPLIT_DATE) |> group_by(state, pathogen) |>
              summarise(train_median_ed = median(ed_percent_visits, na.rm = TRUE), .groups = "drop"),
            by = c("state", "pathogen")) |>
  filter(!is.na(rising_t)) |>
  mutate(period = ifelse(week_end <= SPLIT_DATE, "train", "holdout")) |>
  group_by(pathogen, period) |>
  summarise(event_rate = mean(rising_t),
            pct_events_below_state_median_ed = mean(ed_percent_visits[rising_t == 1] <
                                                      train_median_ed[rising_t == 1]),
            .groups = "drop")

write_csv(thr, "results/tables/revision/r_growth_thresholds.csv")
cat("\n--- 75th-percentile 3-week growth thresholds (ED percentage points), by pathogen ---\n")
print(as.data.frame(thr))
cat("\n--- Event rate and share of events starting from below-median ED level ---\n")
print(as.data.frame(offseason))

## ---- 5. States contributing, by period -------------------------------------------

states_by_period <- d75 |>
  filter(!is.na(rising_t)) |>
  mutate(period = ifelse(week_end <= SPLIT_DATE, "train", "holdout")) |>
  group_by(pathogen, period) |>
  summarise(n_states = n_distinct(state), n_weeks = n_distinct(week_end),
            first_week = min(week_end), last_week = max(week_end), .groups = "drop")

write_csv(states_by_period, "results/tables/revision/r_states_by_period.csv")
cat("\n--- States contributing (>=3 sites), by pathogen and period ---\n")
print(as.data.frame(states_by_period))
