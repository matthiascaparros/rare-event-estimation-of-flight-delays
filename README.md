# Rare-event estimation of extreme flight delays at JFK (2013)

STATS 6CI3 project (Fall 2026), Matthias Caparros

We estimate the probability P(D > c1, A > c2) that a flight is very late at departure (D) and at
arrival (A), at the levels 10^(-2), 10^(-3) and 10^(-4). We fit a mixture of bivariate Student t
distributions on the log scale by EM, and we use importance sampling, the parametric bootstrap and
a simulation study. The results are explained in `report.pdf`.

## Folders

- `data/`: cleaned JFK flights (from the R package `nycflights13`)
- `algo/`: contains all the functions used in the scripts
- `scripts/`: scripts (run in order)
- `results/`: saved results of the scripts (used in the report)
- `report.qmd`: source of the report

## How to run

We used R 4.6.2 with the packages nycflights13 and mvtnorm.
Command to install:

```r
install.packages(c("nycflights13", "mvtnorm", "knitr", "rmarkdown"))
```

The report is written with Quarto. To get the report in pdf:

```bash
quarto render report.qmd
```

The scripts must be run from the project folder, for example:

```bash
Rscript scripts/1_data_cleaning.R
```

All the results are already in `results/`, so each script can also be run alone.

| Script | What it does | Time |
|---|---|---|
| `1_data_cleaning.R` | keeps the JFK flights with both delays | seconds |
| `2_data_exploration.R` | summary and quantiles of the delays | seconds |
| `3_fit_gauss.R` | Gaussian mixture by EM | a few minutes |
| `4_fit_student.R` | Student t mixture by EM | a few minutes |
| `5_fit_log_student.R` | log-Student t mixture by EM (final model) | about 15 min |
| `6_generator_check.R` | simulated tails against the closed form | seconds |
| `7_joint_ev.R` | thresholds c1, c2 and comparison with the data | seconds |
| `8_crudeMC_IS.R` | crude Monte Carlo against importance sampling | seconds |
| `9_bootstrap.R` | parametric bootstrap, R = 2000 | more than 1h on 7 cores |
| `10_simulation_study.R` | relative bias and relative RMSE | less than 30 min |
| `11_coverage.R` | coverage of the bootstrap intervals | more than 1h on 7 cores |

## Parallel computing

Scripts 9 and 11 use `parallel::mclapply` with `cores <- 7`. You can change this number to fit your computer.
Each replicate has its own seed, so the results do not depend on the number of cores.

On Windows, `mclapply` only works with 1 core, so the scripts will be much slower.

Scripts have been run using WSL (Linux).