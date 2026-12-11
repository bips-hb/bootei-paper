# BOOTEI

This repository contains the R/C++ implementation of BOOTstrap Exact
Inference (BOOTEI), simulation studies, and analyses of Soybean and Benzene
data. Analysis inputs, saved results, and figures are included.

## Requirements

- **R >= 4.1** and a **C++17 compiler**: compatible
  [Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows,
  Xcode Command Line Tools on macOS, or a C++ toolchain and R development
  files on Linux.
- R packages (install once):

```r
install.packages(c("Rcpp", "qrng", "ggplot2", "patchwork", "scales", "mlbench"))
```

Simulation and analysis scripts automatically compile `code/bootei.cpp` through
`code/bootei.R` (`Rcpp::sourceCpp()`); no separate package installation is needed.
The Soybean data are supplied by `mlbench`; the Benzene analysis uses the
included `real_data/multivariate/benzene/benzene_data.rds` (see `DATA.md`).

## Reproducing all analyses and figures

Extract the project and keep its directory structure. In R or RStudio, set the
working directory to the folder containing this README:

```r
setwd("C:/path/to/bootei")  # Replace with your project path.

# Restore default simulation and analysis settings.
Sys.unsetenv(c("BOOTEI_REPS", "BOOTEI_PERM", "BOOTEI_BOOT", "BOOTEI_CORES",
               "BOOTEI_NO_AUTORUN", "BENZENE_STAGE", "BENZENE_N_GRID"))

# Univariate simulations
source("simulations/univariate/chi2/01_simulate.R")
source("simulations/univariate/chi2/02_plot.R")
source("simulations/univariate/t_test/01_simulate.R")
source("simulations/univariate/t_test/02_plot.R")
source("simulations/univariate/calibration/01_simulate.R")
source("simulations/univariate/calibration/02_plot.R")

# Multivariate simulations
source("simulations/multivariate/global/01_simulate.R")
source("simulations/multivariate/global/02_plot.R")
source("simulations/multivariate/closed_indip/01_simulate.R")
source("simulations/multivariate/closed_indip/02_plot.R")
source("simulations/multivariate/closed_corr/01_simulate.R")
source("simulations/multivariate/closed_corr/02_plot.R")

# Soybean: analysis, summaries and figure
source("real_data/univariate/soybean/01_analyse.R")
source("real_data/univariate/soybean/02_plot.R")

# Benzene: observed inference and sample-size analysis
source("real_data/multivariate/benzene/01_analyse.R")
source("real_data/multivariate/benzene/02_plot.R")
```

Each `01_simulate.R` or `01_analyse.R` script saves `results.rds` in its own
folder. The corresponding `02_plot.R` reads these results and saves a PDF.
To regenerate **figures only**, run the `02_plot.R` scripts using the included
`results.rds` files. Full analyses overwrite the included results and figures.

## Computational settings

The default settings are 1,000 datasets per simulation scenario, 1,000
sampled permutations and 200 bootstrap replicates, with significance level
0.05. The calibration study uses 10,000 datasets and 10,000 permutations.
Seeds and study-specific settings are defined in the analysis scripts.

On Linux and macOS, the scripts use parallel processing via
`parallel::mclapply()`; native Windows runs use one worker. The default limit
is 64 workers; actual usage depends on the script, system, and tasks.
To set a different limit, run `Sys.setenv(BOOTEI_CORES = 8)` before the analyses; this does not
change the statistical settings. Full analyses can be computationally intensive.
For comparisons with the supplied results, use the default statistical settings
and matching R and package versions.
