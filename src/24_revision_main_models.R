#' 24_revision_main_models.R
#'
#' Purpose:
#'   Revised main analysis for JPH ms#107878 (Reviewer BN, comments 1-2 and 5):
#'     - Two baselines on identical rows: "original" (submitted: state +
#'       week-of-year FE + rising-growth status at t-k) and "rich" (adds ED
#'       percent visits at t-k and its 1-, 2-, 3-week changes; specified
#'       2026-10-21 before any result from it was viewed - see revision_utils.R).
#'     - Holdout uncertainty that respects dependence between rows. Primary:
#'       moving-block bootstrap over calendar weeks, block length 6 (the
#'       3-week outcome window plus the longest 3-week horizon), all states in
#'       a sampled week kept together. Also reported: L = 4 and 8, a state
#'       cluster bootstrap, and the submitted iid row bootstrap for contrast.
#'       All of these are conditional on the fitted models.
#'     - A two-stage bootstrap that also refits the models (training states
#'       resampled as clusters, then holdout weeks resampled in blocks of 6),
#'       so the interval covers model-estimation uncertainty too.
#'     - Each model's own AUC and AUPRC with CIs, and holdout prevalence (the
#'       no-skill AUPRC).
#'     - Harmonic-seasonality version that scores every holdout row (the FE
#'       models cannot score holdout weeks-of-year with no training events).
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv
#'   - data/interim/ed_weekly.csv
#'
#' Output:
#'   - results/tables/revision/r_main_models.csv
#'   - results/tables/revision/r_main_models_bootstrap_variants.csv
#'   - results/tables/revision/r_main_models_refit_bootstrap.csv

source("src/revision_utils.R")
library(parallel)

set.seed(20261021)
B <- 2000
B_REFIT <- 500
L_PRIMARY <- 6

any_cov   <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
ed_weekly <- read_csv("data/interim/ed_weekly.csv", show_col_types = FALSE)
d <- build_growth_data(any_cov, ed_weekly)

grid <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3,
                           baseline = c("original", "rich"), season = c("fe", "harmonic"))

## ---- 1. Point estimates + primary block-bootstrap CIs ----------------------------

main <- purrr::pmap_dfr(grid, function(pathogen, lag_weeks, baseline, season) {
  fe <- fit_eval(model_frame(d, pathogen, lag_weeks), baseline = baseline, season = season)
  idx <- boot_indices(fe$test, B, "block", L = L_PRIMARY)
  bind_cols(
    tibble(pathogen, lag_weeks, baseline, season,
           n_states_test = n_distinct(fe$test$state), n_weeks_test = n_distinct(fe$test$week_end)),
    point_metrics(fe), boot_gain_ci(fe, idx), boot_level_ci(fe, idx),
    tibble(wval_coef = unname(coef(fe$m_comb)["wval_continuous"]),
           wval_or = exp(wval_coef))
  )
})

write_csv(main, "results/tables/revision/r_main_models.csv")

cat("--- AUC gain, week-of-year FE models, block bootstrap L = 6 ---\n")
print(as.data.frame(main |> filter(season == "fe") |>
  transmute(pathogen, lag_weeks, baseline, n_test, auc_base = round(auc_base, 3),
            auc_comb = round(auc_comb, 3),
            auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
            auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi),
            p_le_0 = round(p_auc_gain_le_0, 3))))

cat("\n--- AUC gain, harmonic seasonality (all holdout rows scored), L = 6 ---\n")
print(as.data.frame(main |> filter(season == "harmonic") |>
  transmute(pathogen, lag_weeks, baseline, n_test, auc_base = round(auc_base, 3),
            auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
            auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))

## ---- 2. Bootstrap-scheme comparison (FE models) ------------------------------------

variants <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3,
                               baseline = c("original", "rich")) |>
  purrr::pmap_dfr(function(pathogen, lag_weeks, baseline) {
    fe <- fit_eval(model_frame(d, pathogen, lag_weeks), baseline = baseline)
    schemes <- list(
      "iid rows (submitted)" = boot_indices(fe$test, B, "iid"),
      "week blocks, L = 4"   = boot_indices(fe$test, B, "block", L = 4),
      "week blocks, L = 6"   = boot_indices(fe$test, B, "block", L = 6),
      "week blocks, L = 8"   = boot_indices(fe$test, B, "block", L = 8),
      "state clusters"       = boot_indices(fe$test, B, "state")
    )
    purrr::imap_dfr(schemes, function(idx, nm) {
      bind_cols(tibble(pathogen, lag_weeks, baseline, scheme = nm,
                       auc_gain = auc_mw(fe$p_comb, fe$y) - auc_mw(fe$p_base, fe$y)),
                boot_gain_ci(fe, idx))
    })
  })

write_csv(variants, "results/tables/revision/r_main_models_bootstrap_variants.csv")

cat("\n--- RSV AUC-gain CI by bootstrap scheme ---\n")
print(as.data.frame(variants |> filter(pathogen == "RSV") |>
  transmute(lag_weeks, baseline, scheme, ci = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi))))

## ---- 3. Two-stage refit bootstrap ---------------------------------------------------
## Stage 1: resample training STATES with replacement (whole series), refit both
## models. Resampling states rather than weeks keeps every week-of-year level
## in training, so the FE models always score the same holdout rows.
## Stage 2: resample holdout weeks in blocks of 6 and compute the gains.

refit_one <- function(pathogen, lag_weeks, baseline) {
  sub_all <- model_frame(d, pathogen, lag_weeks)
  fe0 <- fit_eval(sub_all, baseline = baseline)
  train_all <- sub_all |> filter(week_end <= SPLIT_DATE)
  by_state <- split(seq_len(nrow(train_all)), droplevels(train_all$state))
  test_idx <- boot_indices(fe0$test, B_REFIT, "block", L = L_PRIMARY)

  g <- mclapply(seq_len(B_REFIT), function(b) {
    s <- sample.int(length(by_state), length(by_state), replace = TRUE)
    tr <- train_all[unlist(by_state[s], use.names = FALSE), ]
    fe <- tryCatch(fit_eval(sub_all, baseline = baseline, train_override = tr),
                   error = function(e) NULL)
    if (is.null(fe)) return(c(NA_real_, NA_real_))
    ## align to the reference holdout rows (same rows unless a state/week was lost)
    key0 <- paste(fe0$test$state, fe0$test$week_end)
    key  <- paste(fe$test$state, fe$test$week_end)
    m <- match(key0, key)
    i <- test_idx[[b]]
    i <- i[!is.na(m[i])]
    y <- fe$y[m[i]]
    c(auc_mw(fe$p_comb[m[i]], y) - auc_mw(fe$p_base[m[i]], y),
      auprc_ap(fe$p_comb[m[i]], y) - auprc_ap(fe$p_base[m[i]], y))
  }, mc.cores = max(1, detectCores() - 1), mc.set.seed = TRUE)
  g <- do.call(rbind, g)

  tibble(pathogen, lag_weeks, baseline, n_refits_ok = sum(!is.na(g[, 1])),
         auc_gain = auc_mw(fe0$p_comb, fe0$y) - auc_mw(fe0$p_base, fe0$y),
         auc_gain_lo = quantile(g[, 1], 0.025, na.rm = TRUE),
         auc_gain_hi = quantile(g[, 1], 0.975, na.rm = TRUE),
         auprc_gain = auprc_ap(fe0$p_comb, fe0$y) - auprc_ap(fe0$p_base, fe0$y),
         auprc_gain_lo = quantile(g[, 2], 0.025, na.rm = TRUE),
         auprc_gain_hi = quantile(g[, 2], 0.975, na.rm = TRUE),
         p_auc_gain_le_0 = mean(g[, 1] <= 0, na.rm = TRUE))
}

RNGkind("L'Ecuyer-CMRG")
set.seed(20261021)
refit <- tidyr::expand_grid(pathogen = PATHOGENS, lag_weeks = 1:3,
                            baseline = c("original", "rich")) |>
  purrr::pmap_dfr(refit_one)

write_csv(refit, "results/tables/revision/r_main_models_refit_bootstrap.csv")

cat("\n--- Two-stage refit bootstrap (training states + holdout week blocks) ---\n")
print(as.data.frame(refit |>
  transmute(pathogen, lag_weeks, baseline, n_refits_ok,
            auc_gain = fmt_ci(auc_gain, auc_gain_lo, auc_gain_hi),
            auprc_gain = fmt_ci(auprc_gain, auprc_gain_lo, auprc_gain_hi))))
