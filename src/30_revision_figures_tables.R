#' 30_revision_figures_tables.R
#'
#' Purpose:
#'   Display items for the revised Research Letter and Supplement.
#'     - Figure 1 in the submitted format (18): A. RSV national mean series;
#'       B. AUC gain over the simplified baseline; C. AUC gain over the
#'       ED-trend baseline; error bars = week-block bootstrap 95% CIs
#'     - eFigure 2: onset lead time across state-seasons (Reviewer P, comment 2)
#'     - Table 1: both baselines, holdout events, AUC of each model, gains
#'     - eFigure 1: the same scaled national series for every season
#'     - eTables: CSVs assembled for the supplement (31 renders them)
#'   Colors: Figure 1 keeps the submitted figure's palette; eFigure 1 uses
#'   categorical slots 1-2 of the reference palette (blue = wastewater,
#'   orange = ED).
#'
#' Input:
#'   - data/interim/state_week_pathogen_any_coverage.csv
#'   - results/tables/revision/r_main_models.csv (24)
#'   - results/tables/revision/r_lead_time_state_season.csv, r_lead_time_summary.csv (28)
#'
#' Output:
#'   - results/figures/revision/figure1_revised.png
#'   - results/figures/revision/efigure1_seasons_scaled.png
#'   - results/figures/revision/efigure2_onset_timing.png
#'   - results/tables/revision/table1_revised.csv

source("src/revision_utils.R")
library(ggplot2)
library(patchwork)

dir.create("results/figures/revision", recursive = TRUE, showWarnings = FALSE)

COL_WW <- "#2a78d6"   # palette slot 1
COL_ED <- "#eb6834"   # palette slot 2
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; GRID <- "#e6e5e1"

base_theme <- theme_minimal(base_size = 9.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = GRID, linewidth = 0.3),
    axis.line.x = element_line(color = MUTED, linewidth = 0.3),
    axis.ticks.x = element_line(color = MUTED, linewidth = 0.3),
    axis.text = element_text(color = INK2, size = 8),
    axis.title = element_text(color = INK2, size = 8.5),
    strip.text = element_text(color = INK, face = "bold", size = 9.5, hjust = 0),
    plot.title = element_text(color = INK, face = "bold", size = 10),
    plot.subtitle = element_text(color = INK2, size = 8.5),
    plot.tag = element_text(face = "bold", size = 12),
    legend.position = "top", legend.justification = "left",
    legend.title = element_blank(), legend.text = element_text(color = INK2, size = 8.5),
    legend.margin = margin(0, 0, 0, 0)
  )

pathogen_levels <- c("RSV", "Influenza A", "COVID-19")
pathogen_labels <- c("RSV" = "RSV", "Influenza A" = "Influenza", "COVID-19" = "COVID-19")

any_cov <- read_csv("data/interim/state_week_pathogen_any_coverage.csv", show_col_types = FALSE)
nat <- any_cov |>
  filter(number_reporting_sites >= 3) |>
  group_by(pathogen, week_end) |>
  summarise(wval = mean(wval), ed = mean(ed_percent_visits), n_states = n(), .groups = "drop")

scale_range <- function(x) (x - min(x)) / (max(x) - min(x))

## ---- Figure 1: original submitted format (18), revised estimates -------------------
## Same layout, theme, colors, and panel design as the submitted Figure 1
## (18_growth_manuscript_outputs.R). Changes: error bars are the moving-block
## bootstrap CIs (24) instead of the row-level bootstrap, and panel C shows the
## gain over the ED-trend baseline (the paper's main comparison) in the same
## panel design; each model's AUPRC moved to eTable 3.

emphasis_colors <- c("RSV" = "#3B5468", "Influenza" = "#DB9257", "COVID-19" = "#B7AFA3")
emphasis_sizes  <- c("RSV" = 0.9, "Influenza" = 0.6, "COVID-19" = 0.6)

orig_theme <- theme_bw(base_size = 12) +
  theme(
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.ticks = element_line(linewidth = 0.4, color = "black"),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(size = 11),
    panel.border = element_blank(),
    panel.grid.major = element_line(linewidth = 0.35, color = "grey80", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    plot.subtitle = element_text(size = 9.5, color = "grey30", hjust = 0),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(5.5, 12, 8, 5.5)
  )
no_grid <- theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())

gains <- read_csv("results/tables/revision/r_main_models.csv", show_col_types = FALSE) |>
  filter(season == "fe") |>
  mutate(pathogen = factor(ifelse(pathogen == "Influenza A", "Influenza", pathogen),   # outcome = all influenza
                           levels = c("RSV", "Influenza", "COVID-19")),
         x_dodge = lag_weeks + c("RSV" = -0.08, "Influenza" = 0, "COVID-19" = 0.08)[as.character(pathogen)])

## Panel C gets its own, narrower y-axis: on Panel B's scale (to 0.06) its
## near-zero gains collapse onto one line and the endpoint labels collide.
## The 0.01 benchmark line is kept in both panels as the common reference.
make_panel <- function(which_baseline, tag, title, subtitle, ylim, breaks) {
  pd <- gains |> filter(baseline == which_baseline)
  endpoints <- pd |> filter(lag_weeks == 3)
  ggplot(pd, aes(x = x_dodge, y = auc_gain, color = pathogen)) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "grey50") +
    geom_hline(yintercept = 0.01, linetype = "dashed", color = "grey45", linewidth = 0.4) +
    geom_line(aes(group = pathogen, linewidth = pathogen)) +
    geom_errorbar(aes(ymin = auc_gain_lo, ymax = auc_gain_hi), width = 0.09, linewidth = 0.5) +
    geom_point(size = 2) +
    ggrepel::geom_text_repel(
      data = endpoints, aes(label = pathogen),
      hjust = 0, nudge_x = 0.16, direction = "y", size = 3.2, box.padding = 0.4,
      segment.size = 0.3, segment.color = "grey70", show.legend = FALSE,
      min.segment.length = 0.2, xlim = c(NA, 3.6), seed = 1
    ) +
    scale_color_manual(values = emphasis_colors, breaks = c("RSV", "Influenza", "COVID-19")) +
    scale_linewidth_manual(values = emphasis_sizes, guide = "none") +
    scale_x_continuous(breaks = 1:3, expand = expansion(mult = c(0.08, 0.24))) +
    scale_y_continuous(breaks = breaks) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(x = "Lag (weeks)", y = "AUC gain over baseline", tag = tag, title = title, subtitle = subtitle) +
    orig_theme + no_grid
}

p_simplified <- make_panel("original", "B",
                           "Incremental AUC gain from adding wastewater viral activity",
                           "Over the simplified baseline; dashed line = 0.01 benchmark",
                           ylim = c(-0.01, 0.06), breaks = seq(0, 0.06, 0.02))
p_edtrend <- make_panel("rich", "C",
                        "Incremental AUC gain over the ED-trend baseline",
                        "Baseline adds recent ED levels and 1-, 2-, and 3-week changes;\ndashed line = 0.01 benchmark; note narrower y-axis than Panel B",
                        ylim = c(-0.006, 0.016), breaks = seq(-0.005, 0.015, 0.005))

## Panel A exactly as submitted: national mean RSV series, z-scored
rsv_series <- read_csv("data/processed/wastewater_ed_state_week_pathogen.csv", show_col_types = FALSE) |>
  filter(pathogen == "RSV") |>
  group_by(week_end) |>
  summarise(wval = mean(wval), ed_percent_visits = mean(ed_percent_visits), .groups = "drop") |>
  mutate(`Wastewater viral activity` = as.numeric(scale(wval)),
         `ED percent visits` = as.numeric(scale(ed_percent_visits))) |>
  select(week_end, `Wastewater viral activity`, `ED percent visits`) |>
  pivot_longer(-week_end, names_to = "series", values_to = "z_value") |>
  mutate(series = factor(series, levels = c("Wastewater viral activity", "ED percent visits")))

p_timeseries <- ggplot(rsv_series, aes(x = week_end, y = z_value, color = series, linewidth = series)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey70") +
  geom_line() +
  scale_color_manual(values = c("Wastewater viral activity" = "#3B5468", "ED percent visits" = "#DB9257")) +
  scale_linewidth_manual(values = c("Wastewater viral activity" = 0.8, "ED percent visits" = 0.6), guide = "none") +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(x = "Week", y = "Standardized value (z-score)", tag = "A",
       title = "Wastewater viral activity and ED visits over time, RSV",
       subtitle = "National mean across included states, standardized to z scores") +
  orig_theme + theme(legend.position = "top")

fig1 <- (p_timeseries / p_simplified / p_edtrend) + plot_layout(heights = c(1, 1, 1))
ggsave("results/figures/revision/figure1_revised.png", fig1, width = 6.5, height = 11.5, dpi = 400, bg = "white")

## ---- eFigure 2: onset lead time (state-seasons) ---------------------------------------

lead <- read_csv("results/tables/revision/r_lead_time_state_season.csv", show_col_types = FALSE) |>
  mutate(pathogen = factor(pathogen, levels = pathogen_levels),
         lead_c = pmax(pmin(onset_lead_wk, 6), -6))
lead_sum <- read_csv("results/tables/revision/r_lead_time_summary.csv", show_col_types = FALSE) |>
  mutate(pathogen = factor(pathogen, levels = pathogen_levels),
         label = sprintf("Median %s wk\nWastewater first in %d%%",
                         ifelse(onset_lead_median == 0, "0", sprintf("%+d", as.integer(onset_lead_median))),
                         round(100 * pct_ww_onset_earlier)))

pc <- ggplot(lead, aes(lead_c)) +
  geom_bar(fill = "#9b9a95", width = 0.8) +
  geom_vline(xintercept = 0, color = INK, linewidth = 0.35) +
  geom_label(data = lead_sum, aes(x = -6.4, y = Inf, label = label), inherit.aes = FALSE,
             hjust = 0, vjust = 1.1, size = 2.7, color = INK2, lineheight = 0.95,
             fill = "white", label.size = 0, label.padding = unit(1.5, "pt")) +
  facet_wrap(~pathogen, nrow = 1, labeller = labeller(pathogen = pathogen_labels)) +
  scale_x_continuous(breaks = seq(-6, 6, 3), labels = c("<=-6", "-3", "0", "3", ">=6")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = "Weeks by which wastewater onset preceded ED onset (negative = ED first)",
       y = "State-seasons",
       title = "Season onset timing, state level, 2022-2026",
       subtitle = "Onset = first week a series passed halfway from its season minimum to its peak") +
  base_theme

ggsave("results/figures/revision/efigure2_onset_timing.png", pc, width = 7.5, height = 3.2, dpi = 300, bg = "white")


## ---- eFigure 1: every season, scaled ------------------------------------------------

season_window <- tribble(
  ~season,   ~start,                ~end,
  "2022-23", as.Date("2022-10-01"), as.Date("2023-03-31"),
  "2023-24", as.Date("2023-08-05"), as.Date("2024-03-30"),
  "2024-25", as.Date("2024-08-03"), as.Date("2025-03-29"),
  "2025-26", as.Date("2025-08-02"), as.Date("2026-02-28")
)
ef1_data <- purrr::pmap_dfr(season_window, function(season, start, end) {
  nat |> filter(week_end >= start, week_end <= end) |>
    group_by(pathogen) |>
    mutate(`Wastewater score` = scale_range(wval), `ED percent visits` = scale_range(ed),
           wk = as.integer(week_end - start) / 7) |>
    ungroup() |> mutate(season = season)
}) |>
  select(season, pathogen, wk, week_end, `Wastewater score`, `ED percent visits`) |>
  pivot_longer(c(`Wastewater score`, `ED percent visits`), names_to = "series", values_to = "scaled") |>
  mutate(pathogen = factor(pathogen, levels = pathogen_levels),
         series = factor(series, levels = c("Wastewater score", "ED percent visits")))

ef1 <- ggplot(ef1_data, aes(week_end, scaled, color = series)) +
  geom_hline(yintercept = 0.5, color = MUTED, linewidth = 0.3, linetype = "dotted") +
  geom_line(linewidth = 0.6) +
  facet_wrap(~season + pathogen, ncol = 3, scales = "free_x",
             labeller = labeller(pathogen = pathogen_labels, .multi_line = FALSE)) +
  scale_color_manual(values = c("Wastewater score" = COL_WW, "ED percent visits" = COL_ED)) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b %y") +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Scaled to season range (0 = minimum, 1 = peak)",
       title = "National mean wastewater score and ED percent visits, by season",
       subtitle = "2022-23 begins October 1, 2022 (start of the ED dataset), so that season's onset may be truncated") +
  base_theme + theme(strip.text = element_text(size = 8.5))
ggsave("results/figures/revision/efigure1_seasons_scaled.png", ef1, width = 7.5, height = 7.5, dpi = 300, bg = "white")

## ---- Table 1 ----------------------------------------------------------------------------
## State-level gains for both baselines plus the HSA-level gain over the
## ED-trend baseline (32), so the main table carries both geographic scales.

hsa <- read_csv("results/tables/revision/r_hsa_main.csv", show_col_types = FALSE) |>
  filter(set == "Primary: >=1 site, holdout 2025-26", baseline == "rich") |>
  transmute(pathogen, lag_weeks, hsa_auc = auc_base, hsa_gain = auc_gain, hsa_lo = auc_gain_lo,
            hsa_hi = auc_gain_hi, hsa_units = n_units_test)

t1 <- read_csv("results/tables/revision/r_main_models.csv", show_col_types = FALSE) |>
  filter(season == "fe") |>
  select(pathogen, lag_weeks, baseline, auc_base, auc_gain, auc_gain_lo, auc_gain_hi) |>
  pivot_wider(names_from = baseline, values_from = c(auc_base, auc_gain, auc_gain_lo, auc_gain_hi)) |>
  left_join(hsa, by = c("pathogen", "lag_weeks")) |>
  mutate(pathogen = factor(pathogen, levels = pathogen_levels)) |>
  arrange(pathogen, lag_weeks) |>
  transmute(
    Pathogen = ifelse(as.character(pathogen) == "Influenza A", "Influenza", as.character(pathogen)),
    `Horizon (wk)` = lag_weeks,
    `State, simplified baseline AUC` = sprintf("%.3f", auc_base_original),
    `Gain (95% CI)` = fmt_ci(auc_gain_original, auc_gain_lo_original, auc_gain_hi_original),
    `State, ED-trend baseline AUC` = sprintf("%.3f", auc_base_rich),
    `Gain (95% CI) ` = fmt_ci(auc_gain_rich, auc_gain_lo_rich, auc_gain_hi_rich),
    `HSA, ED-trend baseline AUC` = sprintf("%.3f", hsa_auc),
    `Gain (95% CI)  ` = fmt_ci(hsa_gain, hsa_lo, hsa_hi)
  )
write_csv(t1, "results/tables/revision/table1_revised.csv")
print(as.data.frame(t1))
