# Purpose: Compile C++ PopPK model and simulate multi-dose clinical trial regimens

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tibble)
})

simulate_dosing_regimens <- function(model_path = "model/poppk_2cmt.cpp", n_subj = 500, seed = 202611) {
  message("[01_simulate_regimens] Compiling C++ PopPK model...")
  mod <- mread(model_path)
  
  set.seed(seed)
  
  generate_cohort <- function(arm_name, n) {
    tibble(
      ID   = seq_len(n),
      ARM  = arm_name,
      WT   = round(pmin(pmax(rnorm(n, mean = 76, sd = 15), 45), 130), 1),
      EGFR = round(pmin(pmax(rnorm(n, mean = 85, sd = 24), 25), 135), 1)
    )
  }
  
  # Regimen 1: 100 mg QD x 14 days
  idata_qd <- generate_cohort("100 mg QD", n_subj)
  ev_qd    <- ev(amt = 100, ii = 24, addl = 13, cmt = 1)
  sim_qd   <- mod |>
    idata_set(idata_qd) |>
    ev(ev_qd) |>
    mrgsim(end = 336, delta = 0.25) |>
    as_tibble() |>
    left_join(idata_qd, by = "ID")
  
  # Regimen 2: 50 mg BID x 14 days
  idata_bid <- generate_cohort("50 mg BID", n_subj)
  ev_bid    <- ev(amt = 50, ii = 12, addl = 27, cmt = 1)
  sim_bid   <- mod |>
    idata_set(idata_bid) |>
    ev(ev_bid) |>
    mrgsim(end = 336, delta = 0.25) |>
    as_tibble() |>
    left_join(idata_bid, by = "ID")
  
  # Regimen 3: 200 mg Loading Dose at t=0, followed by 100 mg QD (Days 2-14)
  idata_ld <- generate_cohort("200 mg LD + 100 mg QD", n_subj)
  ev_ld    <- ev(amt = 200, time = 0, cmt = 1) + ev(amt = 100, time = 24, ii = 24, addl = 12, cmt = 1)
  sim_ld   <- mod |>
    idata_set(idata_ld) |>
    ev(ev_ld) |>
    mrgsim(end = 336, delta = 0.25) |>
    as_tibble() |>
    left_join(idata_ld, by = "ID")
  
  all_sims <- bind_rows(sim_qd, sim_bid, sim_ld)
  
  # Summarize Day 14 Steady-State PK Metrics (312h to 336h) & Target Attainment
  ss_summary <- all_sims |>
    filter(time >= 312, time <= 336) |>
    group_by(ARM, ID) |>
    summarise(
      Cmax_ss = max(IPRED),
      Cmin_ss = min(IPRED),
      AUC_ss  = sum(diff(time) * (head(IPRED, -1) + tail(IPRED, -1)) / 2),
      .groups = "drop"
    ) |>
    group_by(ARM) |>
    summarise(
      N = n(),
      Median_Cmax_ss = round(median(Cmax_ss), 3),
      P90_Cmax_ss    = round(quantile(Cmax_ss, 0.90), 3),
      Median_Cmin_ss = round(median(Cmin_ss), 3),
      P10_Cmin_ss    = round(quantile(Cmin_ss, 0.10), 3),
      Median_AUC_ss  = round(median(AUC_ss), 2),
      Pct_Above_Efficacy_0_8 = round(mean(Cmin_ss >= 0.8) * 100, 1),
      Pct_Below_Safety_6_5   = round(mean(Cmax_ss <= 6.5) * 100, 1),
      .groups = "drop"
    )
  
  message("[01_simulate_regimens] Completed 1,500 virtual subject simulations.")
  list(mod = mod, sims = all_sims, summary = ss_summary)
}