# R/02_covariate_forest.R
# Purpose: Evaluate steady-state exposure (AUCss) ratios across weight and renal subgroups

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tibble)
})

run_covariate_sensitivity <- function(mod, n_per_group = 400, seed = 202612) {
  message("[02_covariate_forest] Running covariate sensitivity forest simulations...")
  set.seed(seed)
  
  scenarios <- tribble(
    ~Subgroup,                        ~WT, ~EGFR,
    "Reference (70 kg, Normal Renal)", 70,  90,
    "Low Body Weight (50 kg)",         50,  90,
    "High Body Weight (110 kg)",      110,  90,
    "Mild Renal Impairment (eGFR 65)", 70,  65,
    "Mod. Renal Impairment (eGFR 40)", 70,  40,
    "Sev. Renal Impairment (eGFR 20)", 70,  20
  )
  
  ev_100qd <- ev(amt = 100, ii = 24, addl = 13, cmt = 1)
  
  sim_list <- lapply(seq_len(nrow(scenarios)), function(i) {
    sc <- scenarios[i, ]
    idata <- tibble(
      ID   = seq_len(n_per_group),
      WT   = sc$WT,
      EGFR = sc$EGFR
    )
    
    mod |>
      idata_set(idata) |>
      ev(ev_100qd) |>
      mrgsim(end = 336, delta = 0.5) |>
      as_tibble() |>
      mutate(Subgroup = sc$Subgroup) |>
      filter(time >= 312, time <= 336) |>
      group_by(Subgroup, ID) |>
      summarise(
        AUC_ss = sum(diff(time) * (head(IPRED, -1) + tail(IPRED, -1)) / 2),
        .groups = "drop"
      )
  })
  
  all_cov <- bind_rows(sim_list)
  ref_median <- median(all_cov$AUC_ss[all_cov$Subgroup == "Reference (70 kg, Normal Renal)"])
  
  forest_df <- all_cov |>
    mutate(Ratio = AUC_ss / ref_median) |>
    group_by(Subgroup) |>
    summarise(
      Median_AUC = round(median(AUC_ss), 2),
      Ratio_Med  = round(median(Ratio), 3),
      Ratio_P10  = round(quantile(Ratio, 0.10), 3),
      Ratio_P90  = round(quantile(Ratio, 0.90), 3),
      .groups    = "drop"
    ) |>
    mutate(Subgroup = factor(Subgroup, levels = rev(scenarios$Subgroup)))
  
  forest_df
}