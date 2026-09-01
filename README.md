# MultSurvTrialDesign
Exhausting the type I error level in event-driven group-sequential designs with a closed testing procedure for progression-free and overall survival

This repository contains the following R scripts:
- `stat_and var_calc.R`: Compute test statistics for survival data for the endpoints progression-free survival (PFS) and overall survival (OS) in a design with two analyses, as well as the covariance matrix for those four test statistics. Compute inflation factors for local significance levels to exhaust the type I error level in a closed testing procedure.
- `custom_censoring.R`: Generate custom censoring for uncensored data on PFS and OS
- `sim_w_sim_IDM_H0_hpc.R`: Simulate event-driven group-sequential designs with a closed testing procedure for PFS and OS in several scenarios. Estimate the family-wise type I error level under the global null hypothesis for multiple designs.
- `sim_w_sim_IDM_power_hpc.R`: Simulate event-driven group-sequential designs with a closed testing procedure for PFS and OS in several scenarios. Estimate several performance measures (e.g. power for PFS, power for OS, disjunctive power, conjunctive power) for multiple designs with different effects of the experimental therapy.
- `create_figures_fwer.R` and `create_figures.R`. Summarize the estimated type I error levels and performance measures in plots.
- `correlation.R`: Compute Pearson correlation coefficient of PFS and OS in time-homogeneous Markovian multi-state models
- `info_fraction.R`: Estimate the information fraction for OS at the interim analysis by Monte Carlo sampling.
- `example_calc_alpha_spending.R`: Compute power gain for standard group-sequential designs for one endpoint in comparison with a simple Bonferroni correction-

This repository contains the following data:
- In the folder `results/data`: Estimated type I error levels under the global null hypothesis (results of `sim_w_sim_IDM_H0_hpc.R`) and estimated performance measures under alternatives (results of `sim_w_sim_IDM_power_hpc.R`).
- In the folder `results/plots`: Figures created with the scripts `create_figures_fwer.R` and `create_figures.R`.
- Both folders contain subfolders `toy_calculations` and `toy_plots`, respectively. In those folders, simulation results based on smaller number of repetitions that are initiated by the vignette `reproduce_paper` (see below) for demonstration purposes will be stored.

This repository contains the following vignettes:
- `trial_workflow`: Demonstration of the improved testing procedure and comparison with established testing procedures on the basis of simulated data.
- `reproduce_paper`: Showing the workflow of the computations and simulations shown in the manuscript. Enables locally runnable simulations (with smaller repetition numbers) as well as analysis of interim results of the original simulation study.

This repository contains a `renv` folder for capturing the exact R environment and package versions used in this study, ensuring that all simulations and analyses are fully reproducible.