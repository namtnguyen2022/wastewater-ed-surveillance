#' revision_utils.R
#'
#' Purpose:
#'   Shared helpers for the JPH ms#107878 revision scripts (23-30). The
#'   original pipeline (17, 20, 21) re-defines the same growth-outcome build,
#'   model fit, and AUC/AUPRC helpers in each script; the revision runs many
#'   more variants of the same model, so they live here once instead.
#'
#'   Everything in build_growth_data() / fit_eval() reproduces 17/21 exactly
#'   when called with the original settings (baseline = "original",
#'   growth_window = 3, growth_pctile = 75, min_sites = 3) - verified in
#'   23_revision_diagnostics.R against results/tables/growth_gain_bootstrap_ci.csv.
#'
#'   The "rich" ED baseline (Reviewer BN, comment 2) was specified on
#'   2026-10-21, before any result from it was viewed: the original baseline
#'   (state + week-of-year FE + rising-growth status at t-k) plus the actual
#'   ED percent visits at t-k and its 1-, 2-, and 3-week changes ending at t-k.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(fixest)
})

SPLIT_DATE <- as.Date("2025-07-12")   # = quantile(unique(week_end), 0.75, type = 1) in 17/21
PATHOGENS  <- c("RSV", "Influenza A", "COVID-19")

## ---- Metrics (identical to 17/21) -------------------------------------------

auc_mw <- function(prob, outcome) {
  n1 <- sum(outcome == 1); n0 <- sum(outcome == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(prob)
  (sum(r[outcome == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

auprc_ap <- function(prob, outcome) {
  if (sum(outcome == 1) == 0) return(NA_real_)
  ord <- order(prob, decreasing = TRUE)
  outcome_sorted <- outcome[ord]
  precision_at_i <- cumsum(outcome_sorted) / seq_along(outcome_sorted)
  mean(precision_at_i[outcome_sorted == 1])
}

## ---- Growth-outcome dataset -------------------------------------------------
## base: state-week-pathogen rows with wval / wval_lag1-3 / number_reporting_sites
## (data/interim/state_week_pathogen_any_coverage.csv, or a re-downloaded
## vintage built the same way). ed_weekly: data/interim/ed_weekly.csv.

build_growth_data <- function(base, ed_weekly, growth_window = 3, growth_pctile = 75,
                              min_sites = 3, split_date = SPLIT_DATE) {
  base <- base |> filter(number_reporting_sites >= min_sites)

  ed_series <- ed_weekly |>
    arrange(state, pathogen, week_end) |>
    group_by(state, pathogen) |>
    mutate(
      growth = ed_percent_visits - lag(ed_percent_visits, growth_window),
      growth_lag1 = lag(growth, 1), growth_lag2 = lag(growth, 2), growth_lag3 = lag(growth, 3),
      ## rich-baseline ED features, each measured at t-k (k = 1..3)
      ed_lvl_lag1 = lag(ed_percent_visits, 1),
      ed_lvl_lag2 = lag(ed_percent_visits, 2),
      ed_lvl_lag3 = lag(ed_percent_visits, 3),
      ed_d1_lag1 = lag(ed_percent_visits, 1) - lag(ed_percent_visits, 2),
      ed_d1_lag2 = lag(ed_percent_visits, 2) - lag(ed_percent_visits, 3),
      ed_d1_lag3 = lag(ed_percent_visits, 3) - lag(ed_percent_visits, 4),
      ed_d2_lag1 = lag(ed_percent_visits, 1) - lag(ed_percent_visits, 3),
      ed_d2_lag2 = lag(ed_percent_visits, 2) - lag(ed_percent_visits, 4),
      ed_d2_lag3 = lag(ed_percent_visits, 3) - lag(ed_percent_visits, 5),
      ed_d3_lag1 = lag(ed_percent_visits, 1) - lag(ed_percent_visits, 4),
      ed_d3_lag2 = lag(ed_percent_visits, 2) - lag(ed_percent_visits, 5),
      ed_d3_lag3 = lag(ed_percent_visits, 3) - lag(ed_percent_visits, 6)
    ) |>
    ungroup() |>
    select(state, week_end, pathogen, growth, starts_with("growth_lag"),
           starts_with("ed_lvl_lag"), starts_with("ed_d"))

  thresholds <- ed_series |>
    filter(week_end <= split_date) |>
    group_by(state, pathogen) |>
    summarise(growth_p = quantile(growth, growth_pctile / 100, na.rm = TRUE), .groups = "drop")

  base |>
    inner_join(thresholds, by = c("state", "pathogen")) |>
    left_join(ed_series, by = c("state", "week_end", "pathogen")) |>
    mutate(
      rising_t = as.integer(growth > growth_p),
      rising_prior1 = as.integer(growth_lag1 > growth_p),
      rising_prior2 = as.integer(growth_lag2 > growth_p),
      rising_prior3 = as.integer(growth_lag3 > growth_p),
      wval_high_lag1 = as.integer(wval_lag1 >= 4),
      wval_high_lag2 = as.integer(wval_lag2 >= 4),
      wval_high_lag3 = as.integer(wval_lag3 >= 4)
    )
}

## Pathogen x lag modelling frame, with the same complete-case rule as 17/21.
## Rich ED columns are carried for every baseline so that the original and
## rich comparisons are always made on the identical set of rows.
model_frame <- function(d, pathogen_i, k) {
  d |>
    filter(pathogen == pathogen_i) |>
    transmute(
      state = factor(state),
      ## harmonic seasonality (2 harmonics of week-of-year), used only by the
      ## season = "harmonic" sensitivity that can score every holdout row
      h_s1 = sin(2 * pi * week_number / 52.18), h_c1 = cos(2 * pi * week_number / 52.18),
      h_s2 = sin(4 * pi * week_number / 52.18), h_c2 = cos(4 * pi * week_number / 52.18),
      week_number = factor(week_number), week_end,
      rising_t,
      wval_continuous = .data[[paste0("wval_lag", k)]],
      wval_alert      = .data[[paste0("wval_high_lag", k)]],
      rising_prior    = .data[[paste0("rising_prior", k)]],
      ed_lvl = .data[[paste0("ed_lvl_lag", k)]],
      ed_d1  = .data[[paste0("ed_d1_lag", k)]],
      ed_d2  = .data[[paste0("ed_d2_lag", k)]],
      ed_d3  = .data[[paste0("ed_d3_lag", k)]]
    ) |>
    filter(complete.cases(across(-week_end)))
}

BASELINE_RHS <- c(
  original = "rising_prior",
  rich     = "rising_prior + ed_lvl + ed_d1 + ed_d2 + ed_d3"
)

## Fit baseline and combined (baseline + wastewater) on train, predict on the
## scorable test rows. Mirrors 17/21: rows in FE groups that fixest drops for
## perfect prediction (all-0 or all-1 outcome) are dropped from training, and
## test rows whose state/week-of-year level is absent from training are not
## scorable. Returns predictions plus row bookkeeping for the flow table.
fit_eval <- function(sub_all, baseline = "original", exposure = "wval_continuous",
                     split_date = SPLIT_DATE, test_end = as.Date("2100-01-01"),
                     train_start = as.Date("1900-01-01"), season = c("fe", "harmonic"),
                     train_override = NULL) {
  season <- match.arg(season)
  rhs_base <- BASELINE_RHS[[baseline]]
  if (season == "fe") {
    fe_part <- "| state + week_number"
  } else {
    rhs_base <- paste(rhs_base, "+ h_s1 + h_c1 + h_s2 + h_c2")
    fe_part <- "| state"
  }
  f_base <- as.formula(paste("rising_t ~", rhs_base, fe_part))
  f_comb <- as.formula(paste("rising_t ~", exposure, "+", rhs_base, fe_part))
  f_trial <- as.formula(paste("rising_t ~ wval_alert + wval_continuous +", BASELINE_RHS[["rich"]],
                              if (season == "harmonic") "+ h_s1 + h_c1 + h_s2 + h_c2", fe_part))

  train_all <- if (is.null(train_override)) {
    sub_all |> filter(week_end <= split_date, week_end >= train_start)
  } else train_override
  test <- sub_all |> filter(week_end > split_date, week_end <= test_end)

  m_trial <- feglm(f_trial, data = train_all, family = binomial(), notes = FALSE, warn = FALSE)
  train <- train_all[fixest::obs(m_trial), ]

  m_base <- feglm(f_base, data = train, family = binomial(), notes = FALSE, warn = FALSE)
  m_comb <- feglm(f_comb, data = train, family = binomial(), notes = FALSE, warn = FALSE)

  scorable <- (season == "harmonic" |
                 test$week_number %in% levels(droplevels(train$week_number))) &
              test$state %in% levels(droplevels(train$state))
  test_s <- test[scorable, ]
  p_base <- predict(m_base, newdata = test_s, type = "response")
  p_comb <- predict(m_comb, newdata = test_s, type = "response")
  ok <- complete.cases(p_base, p_comb, test_s$rising_t)

  list(
    m_base = m_base, m_comb = m_comb, train = train,
    test = test_s[ok, ], p_base = p_base[ok], p_comb = p_comb[ok],
    y = test_s$rising_t[ok],
    n_train_all = nrow(train_all), n_train = nrow(train),
    n_test_all = nrow(test), n_test = sum(ok),
    n_test_unscorable = sum(!scorable),
    events_test_all = sum(test$rising_t), events_test_unscorable = sum(test$rising_t[!scorable])
  )
}

point_metrics <- function(fe) {
  tibble(
    n_test = fe$n_test, n_events = sum(fe$y), prevalence = mean(fe$y),
    auc_base = auc_mw(fe$p_base, fe$y), auc_comb = auc_mw(fe$p_comb, fe$y),
    auprc_base = auprc_ap(fe$p_base, fe$y), auprc_comb = auprc_ap(fe$p_comb, fe$y)
  ) |>
    mutate(auc_gain = auc_comb - auc_base, auprc_gain = auprc_comb - auprc_base)
}

## ---- Bootstrap resampling of the holdout ------------------------------------
## Returns a list of B integer index vectors into the test rows.
##   iid:   rows sampled independently (what 21 did)
##   block: moving-block bootstrap over calendar weeks, circular, block length
##          L; every state's row in a sampled week comes along with it, so
##          cross-state co-movement within a week and short-run serial
##          dependence within L weeks are both preserved
##   state: cluster bootstrap over states (whole state time series resampled)
boot_indices <- function(test, B, type = c("iid", "block", "state"), L = 4) {
  type <- match.arg(type)
  n <- nrow(test)
  if (type == "iid") return(replicate(B, sample.int(n, n, replace = TRUE), simplify = FALSE))
  if (type == "state") {
    by_state <- split(seq_len(n), droplevels(test$state))
    return(replicate(B, unlist(by_state[sample.int(length(by_state), length(by_state), replace = TRUE)],
                               use.names = FALSE), simplify = FALSE))
  }
  weeks <- sort(unique(test$week_end))
  W <- length(weeks)
  by_week <- split(seq_len(n), factor(test$week_end, levels = weeks))
  n_blocks <- ceiling(W / L)
  replicate(B, {
    starts <- sample.int(W, n_blocks, replace = TRUE)
    wk <- as.vector(outer(0:(L - 1), starts, function(o, s) ((s - 1 + o) %% W) + 1))[seq_len(W)]
    unlist(by_week[wk], use.names = FALSE)
  }, simplify = FALSE)
}

boot_gain_ci <- function(fe, idx_list) {
  g <- vapply(idx_list, function(i) {
    y <- fe$y[i]
    c(auc_mw(fe$p_comb[i], y) - auc_mw(fe$p_base[i], y),
      auprc_ap(fe$p_comb[i], y) - auprc_ap(fe$p_base[i], y))
  }, numeric(2))
  tibble(
    auc_gain_lo = quantile(g[1, ], 0.025, na.rm = TRUE), auc_gain_hi = quantile(g[1, ], 0.975, na.rm = TRUE),
    auprc_gain_lo = quantile(g[2, ], 0.025, na.rm = TRUE), auprc_gain_hi = quantile(g[2, ], 0.975, na.rm = TRUE),
    p_auc_gain_le_0 = mean(g[1, ] <= 0, na.rm = TRUE)
  )
}

boot_level_ci <- function(fe, idx_list) {
  m <- vapply(idx_list, function(i) {
    y <- fe$y[i]
    c(auc_mw(fe$p_base[i], y), auc_mw(fe$p_comb[i], y),
      auprc_ap(fe$p_base[i], y), auprc_ap(fe$p_comb[i], y))
  }, numeric(4))
  q <- apply(m, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  tibble(auc_base_lo = q[1, 1], auc_base_hi = q[2, 1], auc_comb_lo = q[1, 2], auc_comb_hi = q[2, 2],
         auprc_base_lo = q[1, 3], auprc_base_hi = q[2, 3], auprc_comb_lo = q[1, 4], auprc_comb_hi = q[2, 4])
}

fmt_ci <- function(est, lo, hi, digits = 3) {
  f <- paste0("%+.", digits, "f")
  sprintf(paste0(f, " (", f, " to ", f, ")"), est, lo, hi)
}
