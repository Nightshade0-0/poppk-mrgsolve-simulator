# Master Orchestrator: Compile C++ PopPK Model -> Simulate Regimens & Covariates -> Export Tables & Figures

suppressPackageStartupMessages({
  library(readr)
})

source("R/01_simulate_regimens.R")
source("R/02_covariate_forest.R")
source("R/03_generate_plots.R")

run_project3 <- function() {
  start_time <- Sys.time()
  dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
  message("=== Starting Project 3: mrgsolve Continuous-Time PopPK Simulator ===")
  
  reg_res    <- simulate_dosing_regimens(model_path = "model/poppk_2cmt.cpp", n_subj = 500)
  forest_res <- run_covariate_sensitivity(reg_res$mod, n_per_group = 400)
  
  write_csv(reg_res$summary, "outputs/tables/regimen_exposure_summary.csv")
  write_csv(forest_res,      "outputs/tables/covariate_forest_summary.csv")
  
  generate_pk_plots(reg_res$sims, forest_res, fig_dir = "outputs/figures")
  
  elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2)
  message(sprintf("=== Project 3 Completed in %s seconds ===", elapsed))
  
  cat("\n--- Steady-State Regimen Target Attainment ---\n")
  print(reg_res$summary)
  
  cat("\n--- Covariate Exposure Ratios (100 mg QD) ---\n")
  print(forest_res)
}

run_project3()