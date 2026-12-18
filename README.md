# Functional Quantile Treatment Effects with Covariate-Balancing Functional Propensity Scores

This folder contains the R scripts and results for the simulation studies in Section 4. To inspect the reported estimates, open the CSV files listed under [Results](#results). To run an analysis, choose the corresponding script below.

## Running the scripts

Use R on macOS or Linux. Install the required packages once in the R console.

```r
install.packages(c("mvtnorm", "quantreg", "doParallel", "foreach",
                   "pbapply", "ggplot2", "kernlab"))
```

Run the `Rscript` commands in a terminal from the folder containing this README. The commands for individual settings write to the current folder. Commands that target `results/` update files there. Use a working copy to keep the supplied results intact.

### Estimation

| File | Purpose | Run in a terminal |
| --- | --- | --- |
| [simulation_main.R](simulation_main.R) | Runs the functional models, combines the slope results and calls the diagnostic and interval scripts. Writes to the specified output folder. | `Rscript simulation_main.R output` |
| [setting_1.R](setting_1.R) | Fits the baseline model with one covariate. Saves the slope estimates used for the four trajectory pairs. | `Rscript setting_1.R` |
| [setting_23.R](setting_23.R) | Fits Settings 2 and 3, which share a linear treatment–covariate relationship and differ in the outcome model. | `Rscript setting_23.R` |
| [setting_45.R](setting_45.R) | Fits Settings 4 and 5, where the first covariate depends quadratically on the first score. | `Rscript setting_45.R` |
| [setting_6.R](setting_6.R) | Evaluates the estimators under a Gaussian mixture design. | `Rscript setting_6.R` |
| [Vector method.R](Vector%20method.R) | Fits the vector benchmark by ridge-penalized weighted quantile regression. Writes both vector CSVs to the script folder. | `Rscript "Vector method.R"` |

### Diagnostics, intervals and figures

| File | Purpose | Run in a terminal |
| --- | --- | --- |
| [weights_diagnosis.R](weights_diagnosis.R) | Reads the saved `*_raw.rds` files from subfolders of `results/` and produces weight summaries and covariate-balance plots. | `Rscript weights_diagnosis.R results` |
| [slope_bands.R](slope_bands.R) | Computes pointwise slope intervals and summarizes their coverage and length. | `Rscript slope_bands.R` |
| [pairs_tables.R](pairs_tables.R) | Computes FQTE interval results and plots the trajectory pairs. Uses saved Setting 1 slope estimates for the point-estimation table. | `Rscript pairs_tables.R` |

To redraw the slope figures from saved estimates, use `Rscript slope_bands.R plot results`. To rebuild the FQTE tables from existing slope estimates and interval files, use `Rscript pairs_tables.R results`. Replace `results` with your output folder when working with a separate run.

### Shared functions and input files

The estimation scripts load the weighting functions and reference files automatically. Keep them alongside the scripts.

| File | Purpose | Load or run |
| --- | --- | --- |
| [FCBPS.R](FCBPS.R) | Defines `FCBPS()` for parametric balancing weights. | In R, `source("FCBPS.R")` |
| [npFCBPS.R](npFCBPS.R) | Defines `npFCBPS.Functional()` for nonparametric balancing weights. | In R, `source("npFCBPS.R")` |
| [het_truth.R](het_truth.R) | Optional utility that replaces both reference files and writes `truth_coefficients.csv`. | In a terminal, `Rscript het_truth.R` |
| [het_truth.rds](het_truth.rds) | Reference slope functions for heteroscedastic errors. | In R, `readRDS("het_truth.rds")` |
| [pair_truth.rds](pair_truth.rds) | The four trajectory pairs and their reference FQTEs. | In R, `readRDS("pair_truth.rds")` |

## Results

Open any CSV in a spreadsheet or read it in R with `read.csv()`, for example `read.csv("results/ise_tables.csv")`.

| File | Contents | Manuscript |
| --- | --- | --- |
| [results/ise_tables.csv](results/ise_tables.csv) | Functional slope estimates summarized by MISE, AISE and ISB. | Table 1 and Tables S2–S5 |
| [vector_slope.csv](vector_slope.csv) | Vector slope results summarized by MedSE, MSE and SB. | Table 1 and Tables S2–S5 |
| [results/pairs_table.csv](results/pairs_table.csv) | Bias, variance and RMSE of the functional FQTE estimators. | Table 2 and Tables S6–S9 |
| [vector_pairs.csv](vector_pairs.csv) | Bias, variance and RMSE of the vector FQTE estimators. | Table 2 and Tables S6–S9 |
| [results/slope_coverage.csv](results/slope_coverage.csv) | Coverage and mean interval length at each grid point. Table 3 averages both measures over the grid. | Table 3 |
| [results/pairs_coverage.csv](results/pairs_coverage.csv) | Coverage and mean interval length for each trajectory pair. | Table 3 and Table S1 |
| [results/balance_long.csv](results/balance_long.csv) | F-statistics for the association between each retained score and the covariates. | Figures S1–S2 |
| [results/weights_summary.csv](results/weights_summary.csv) | Effective sample sizes, maximum weights, weighted correlations and convergence diagnostics. | Section 4.1 |

### Figures and intermediate files

The following paths are relative to [results/](results/).

| Path | Contents |
| --- | --- |
| [F_Statistics_Figure/](results/F_Statistics_Figure/) | Boxplots of F-statistics before and after weighting (Figures S1–S2). |
| [Slope_Boostrap_Figure/](results/Slope_Boostrap_Figure/) | Pointwise slope intervals plotted against the reference slope (Figure S3). |
| [Pairs_Figure/](results/Pairs_Figure/) | Plots of the four treatment trajectory pairs. |
| [bands_N400.rds](results/bands_N400.rds), [bands_N800.rds](results/bands_N800.rds) | Saved slope estimates for redrawing Figure S3. |
| [coverage/](results/coverage/) | Per-replication FQTE estimates and intervals used by `pairs_tables.R`. |
| `setting_*_N*/` | Each folder contains raw simulation objects (`*_raw.rds`), fitted slopes (`*_beta.rds`) and error summaries (`*_ise.rds`) for one group of settings and sample size. |

## License

The code is released under the MIT License; see [LICENSE](LICENSE).
