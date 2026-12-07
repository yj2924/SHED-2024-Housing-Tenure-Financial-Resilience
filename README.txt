Housing Tenure and Financial Resilience: Evidence from the 2024 SHED
STAT GR5291 Advanced Data Analysis, Group 4, Columbia University (Fall 2026)
Hanyi Yu, Lin Du, Yuxuan Ji, Zexu Chen, Runze Huang, Junguang Jia

REPRODUCTION INSTRUCTIONS

1. Data
   Download the 2024 SHED public-use CSV from the Federal Reserve
   (https://www.federalreserve.gov/consumerscommunities/shed_data.htm,
   doi:10.17016/datasets.002) and unzip public2024.csv into this directory.
   Expected file: 12,295 rows, 751 fields,
   MD5 d8788b7df7d47acf769f14993750915c.
   The microdata are not redistributed in this repository.

2. Software
   R (tested with R 4.3 and 4.5) with the packages survey, splines, dplyr,
   tidyr, ggplot2 and scales.

3. Run, from this directory
   Rscript SHED_Group4_Complete_Analysis.R public2024.csv results
   Rscript render_report_figures.R results results/figures

   The first script reproduces every estimate in the report, writes the
   aggregate result tables to results/ and draws the original figures.
   The second script needs only the result tables in results/; it draws the
   adjustment, bootstrap distribution, age, sensitivity and balance figures
   into results/figures. The full analysis takes about 25 minutes; setting
   the environment variable SHED_WORKERS=2 runs the bootstraps in parallel
   on macOS or Linux.

4. Random seeds
   The M0 bootstrap pair (adults resampled, states resampled) and the M5
   state bootstrap use seed 123, with 2,000 replicates each.
   The first five-fold cross-validation split uses seed 20261102; the 20
   repeated splits are listed in results/cv_repeated_splits.csv.
   Spline knots are fixed across bootstrap refits and re-estimated within
   each training fold in cross-validation.

5. Files
   SHED_Group4_Complete_Analysis.R  complete analysis (EDA, reference model,
                                    Q1, Q2, Q3, mortgage model, sensitivity
                                    analyses, figures)
   render_report_figures.R          report figures from the result tables
   results/                         aggregate result tables (CSV)
   results/eda_tables/              exploratory data analysis tables
   figures/                         report figures
   figures/eda/                     exploratory figures

   Supplementary PDFs referred to in the report:
   figures/fig3_q2_bootstrap.pdf    bootstrap replicate distributions for the
                                    four uncertainty estimates (Table 3)
   figures/fig5_sensitivity.pdf     sensitivity estimates with their
                                    intervals (Table B2)

All outputs are aggregate statistics; no respondent-level data are written.
The estimates are adjusted associations, not causal effects of housing tenure.
