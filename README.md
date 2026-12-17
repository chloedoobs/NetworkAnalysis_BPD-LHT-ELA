# Borderline personality disorder, life history and early life adversity: a survey weighted network analysis

Analysis code for:

Doobay, C., Hoertel, N., Jacquet, P. O., & Baptista, A. 

This repository contains the R code for a network analysis of borderline personality disorder (BPD) symptoms, life history indicators and early life adversity (ELA), using Wave 2 of the National Epidemiologic Survey on Alcohol and Related Conditions (NESARC).

## Data

The NESARC data is not included in this repository and cannot be shared. The data is not publicly available. Researchers who wish to use them must apply to the National Institute on Alcohol Abuse and Alcoholism (NIAAA).

To run the code, place the data files in a folder called `data/` in the project root. This folder is excluded from the repository by `.gitignore`.

## Analysis overview

- **Networks:** regularised partial correlation networks (EBICglasso, gamma = 0.5), adjusted for age.
- **Correlations:** survey weighted Pearson correlations (phi coefficients for binary items), using the NESARC final weights.
- **Missing data:** multiple imputation by chained equations (20 imputations); network edges are averaged across imputations. Complete case (listwise) networks are estimated as a sensitivity analysis.
- **Communities:** clique percolation, with clique size and intensity chosen by fuzzy modularity.
- **ELA models:** each network is estimated for three specifications of early life adversity: Cumulative, Subconstruct and Deprivation/Threat.

## Run order

Run the scripts in this order. `NetworkModelSetup.R` is sourced by the others and does not need to be run on its own.

| Step | Script | What it does |
|---|---|---|
| 0 | [DATA MANAGEMENT SCRIPTS 1 TO 3] | Build the analysis dataset from the raw NESARC files |
| | `NetworkModelSetup.R` | Packages, file paths, variable lists, ELA scores and shared helper functions |
| 1 | `MissingStatsInvestigation.R` | Little's MCAR test, comparison of included and excluded participants, missing data patterns |
| 1 | `LogisticRegression.R` | Tests whether missingness is predicted by observed variables |
| 2 | `MultipleImputation_v2.R` | Creates the 20 imputed datasets and adds the ELA scores |
| 3 | `DescriptiveStatistics-Imp.R` | Weighted descriptive statistics: all participants, complete cases and imputed data |
| 4 | `MICENetworkWeighted_Adjusted.R` | Main analysis: weighted networks pooled across imputations, centrality and clique percolation |
| 4 | `MICENetworkUnweighted_Adjusted.R` | Unweighted networks, with bootstrapped edge accuracy and centrality stability |
| 4 | `ListWiseNetworkWeighted_Adjusted.R` | Weighted networks on the complete case sample |
| 4 | `ListWiseNetworkUnweighted_Adjusted.R` | Unweighted complete case networks, with bootstrapped stability |
| 5 | `MICENetworkWeighted_BySex.R` | Separate networks for men and women, adjusted for age within each sex |
| 5 | `FocalNodeAnalysis_Adjusted.R` | Tests whether age at first sexual intercourse remains an overlapping node when other life history nodes are removed |
| 5 | `NetworkCompTests.R` (sources `NCTSource.R`) | Compares networks across ELA models, weighted and unweighted, and imputed and complete case data |
| 6 | `MICENetworkWeighted_AgeModeration.R` | 

## How to run

1. Open the project in RStudio (the `.Rproj` file), so that file paths work through the `here` package.
2. In RStudio, go to Tools, Global Options, General: untick "Restore .RData into workspace at startup" and set "Save workspace to .RData on exit" to Never.
3. Restart R before running each script.
4. Each network script has a Setup section at the top. Run it first; every later section loads what it needs from the results folder, so it can then be run on its own.

Results are written to `results/`, which is also excluded from the repository.

## Software

R 2026.06.0+242. Main packages: qgraph, bootnet, mice, survey, jtools, CliquePercolation, mgm, NetworkComparisonTest

## Contact

Chloe Doobay, chloedoobay@gmail.com
