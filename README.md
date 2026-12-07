# Housing Tenure and Financial Resilience: Evidence from the 2024 SHED

STAT GR5291 Advanced Data Analysis, Group 4, Columbia University (Fall 2026)
Hanyi Yu, Lin Du, Yuxuan Ji, Zexu Chen, Runze Huang, Junguang Jia

Do renters and homeowners differ in their probability of covering a hypothetical $400
emergency expense exclusively with cash or its equivalent, after adjusting for income, age,
education and employment? This repository contains the complete R code behind our final
report, together with the aggregate results and figures it produces.

## Contents

- `SHED_Group4_Complete_Analysis.R`: one script with all project code (Parts 0-6 below)
- `render_report_figures.R`: redraws the report figures from the result tables alone
- `README.txt`: plain-text reproduction instructions
- `results/`: aggregate result tables written by the script (CSV)
- `results/eda_tables/`: tables from the exploratory data analysis
- `figures/`: figures used in the report
- `figures/eda/`: exploratory figures

Script structure:

- **Part 0** Data preparation, covariates, survey design, shared functions
- **Part 1A** Exploratory data analysis (all tables and figures)
- **Part 1B** Descriptive statistics and figure inputs used in the report
- **Part 2** Reference model; Q1 additional confounders; Q2 state-clustered inference; Q3 tenure-by-age interaction; mortgage model
- **Part 3** Q2: adult-level versus state-level cluster bootstrap for the reference gap
- **Part 4** Q3: reliability of the age-by-tenure cells
- **Part 5** Sensitivity analyses
- **Part 6** Report figures

## Data

The 2024 Survey of Household Economics and Decisionmaking (SHED) public-use file is
published by the Board of Governors of the Federal Reserve System:
https://www.federalreserve.gov/consumerscommunities/shed_data.htm
(doi:10.17016/datasets.002). The data are not redistributed here. Download the 2024 CSV and
unzip `public2024.csv` (12,295 rows, 751 fields, MD5 `d8788b7df7d47acf769f14993750915c`).

## How to run

Requires R (tested with R 4.3 and 4.5) and the packages `survey`, `dplyr`, `tidyr`,
`ggplot2`, `scales` and `splines`.

```sh
Rscript SHED_Group4_Complete_Analysis.R public2024.csv results
Rscript render_report_figures.R results results/figures
```

The second command needs only the result tables and redraws the adjustment, bootstrap,
age, sensitivity and balance figures.

The full run takes about 25 minutes (it includes several 2,000-replicate bootstraps and 20
repeated five-fold cross-validations). On macOS or Linux, setting `SHED_WORKERS=2` runs the
bootstraps in parallel. All outputs are aggregate statistics; no respondent-level data are
written.

## Main results

- Observed gap (renters minus owners): -33.7 percentage points.
- Reference adjusted gap: -11.1 pp (95% CI -13.3 to -8.9); conditional odds ratio 0.53.
- Q1: -10.2 pp with household and background controls; -7.5 pp with wealth proxies.
- Q2: state-level cluster bootstrap s.d 1.05 pp versus adult-level bootstrap 1.11 pp; all intervals exclude zero.
- Q3: the gap is largest at ages 60-74 (-24.0 pp) and robust to record-quality checks; the 75+ estimate is unstable.

These are adjusted associations, not causal effects of housing tenure.
