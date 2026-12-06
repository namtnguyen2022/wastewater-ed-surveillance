# Wastewater viral activity and respiratory ED visits

Essential reproducibility files for JMIR Public Health and Surveillance manuscript 107878: **Incremental Predictive Value of Public Wastewater Viral Activity for Rising Respiratory Emergency Department Visits: A Pathogen-Specific Analysis**.

## Contents

- `archive/`: exact July 4 and October 21, 2026 CDC extracts, original download manifests, and SHA-256 checksums.
- `src/` and `config/`: 13 original R scripts and two configuration files needed for the reported main and supplementary analyses.
- `results/tables/revision/`: saved primary model results and the 500-refit bootstrap results, for direct comparison with Tables 1/eTable 2 and eTable 3.
- `results/tables/growth_gain_bootstrap_ci.csv`: a small reference file required by script 23's original numerical replication check.

## Exact inputs

Extract `archive/CDC_Exact_Extracts_20260704_20261021.zip` into the repository root. It creates `data/raw/` and `data/raw_vintage_20261021/`.

| Download | CDC dataset ID | Role |
| --- | --- | --- |
| July 4, 2026 | `vjzj-u7u8`, `atcp-73re` | Primary state ED and wastewater inputs |
| October 21, 2026 | `vjzj-u7u8`, `atcp-73re` | Revised-data and later-week comparisons |
| October 21, 2026 | `rdmq-nq56` | Sub-state ED input for HSA analyses |

These are aggregate public CDC surveillance data. Historical values change on the live portals; use these extracts to reproduce the analysis. Neither download reconstructs every value that was available in real time. Source URLs, download dates, row counts, and file checksums are retained in the archive manifests.

## Run order

Run each script in a separate R session from the repository root. Required packages are dplyr, readr, tidyr, purrr, fixest, ggplot2, patchwork, ggrepel, yaml, lubridate, and rlang; `parallel` is included with R. The original project used R 4.5.1 and fixest 0.14.2. The refit bootstrap uses `parallel::mclapply` and is intended for macOS/Linux.

Create `data/interim`, `data/processed`, `results/figures`, `results/figures/revision`, `results/tables`, and `results/tables/revision` before running. Execute the scripts in this order (for example, `Rscript src/03_wastewater_coverage.R`):

| Order | Script numbers | Reported output |
| --- | --- | --- |
| 1 | 03, 04, 05 | Weekly ED/wastewater series and analysis inputs |
| 2 | 23 | Sample flow and thresholds, eTable 1 |
| 3 | 24 | Main models, Table 1/eTable 2; refit and seasonality sensitivities, eTable 3 |
| 4 | 26 | Revised-data and later-week evaluations, eTable 4 |
| 5 | 28 | Regional, timing, and alert evaluations, eTables 4–5 |
| 6 | 29, 31 | Outcome/exposure sensitivities, eTable 3 |
| 7 | 32 | HSA comparison, Table 1/eTable 2 |
| 8 | 33 | Earlier-summer checks, eTable 4 |
| 9 | 30 | Main table and figures, including eFigure 1 |

`revision_utils.R` is sourced by the revision scripts. Script numbers are retained from the original project. Some historical comments use earlier supplementary-table numbering. Required scripts are unchanged; they may also generate secondary diagnostics. The complete numerical pipeline has not been rerun during preparation of this archive.

## Thresholds and uncertainty

Outcome thresholds are state–pathogen-specific training-period 75th percentiles. Script 24 computes them before the two-stage bootstrap and holds them fixed across its 500 model refits. The refit intervals account for model-refitting uncertainty conditional on those thresholds; they do not capture threshold-estimation uncertainty. Primary holdout-only intervals are also conditional on fitted models. The refit results are in `results/tables/revision/r_main_models_refit_bootstrap.csv` (current eTable 3).

CDC data retain their source attribution and applicable terms. No additional software license has been assigned.
