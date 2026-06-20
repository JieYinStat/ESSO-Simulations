# Code for "An Efficient Subsampling Algorithm for Big Data with Interaction Effects under Measurement Constraints"

This repository contains the simulation and real-data analysis code accompanying the paper *"An Efficient Subsampling Algorithm for Big Data with Interaction Effects under Measurement Constraints"*.

## Contents

- **`Auxiliary_Functions.R`**: Auxiliary functions shared across the simulation and data analysis scripts.
- **`Toy_Example.R`**: Code for the toy example used to generate Figure 1 in the paper.
- **`qqplot.R`**: Code for producing the Q-Q plots shown in Figure 2.
- **`Simulation_1.R`** and **`Simulation_2.R`**: Scripts for the estimation accuracy studies reported in Section 5.1, generating Figures 3, Figure 4 and Table 1.
- **`VariableSelection.R`**: Code for the variable selection simulations described in Section 5.2, generating Figure 5.
- **`Bohachevsky.R`**: Code for the predictive performance study under the Bohachevsky function in Section 5.3, generating Figure 6.
- **`power.R`**: Code for the real-data analysis in Section 5.4, generating Figure 7. The power consumption data are available from the [UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/849/power+consumption+of+tetouan+city).
- **`power.csv`**: The Tetouan City power consumption data used by `power.R`.

## Requirements

The scripts require the `ESSO` R package and the R packages loaded at the beginning of each script, including `tidyverse`, `furrr`, `latex2exp`, and `patchwork`.

Install the `ESSO` package from GitHub before running the simulation scripts:

```r
# install.packages("remotes")
remotes::install_github("JieYinStat/ESSO-package")
```

Some simulations use 500 replications and parallel computation. You may need to reduce the number of workers in each script if your machine has fewer CPU cores.

## Author

Jie Yin
