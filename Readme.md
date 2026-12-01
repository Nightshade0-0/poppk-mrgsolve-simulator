# Continuous-Time 2-Compartment PopPK Simulator (`mrgsolve`)

A high-throughput Population Pharmacokinetic (PopPK) simulation engine compiled in C++ via `{mrgsolve}` for clinical dose selection, regimen optimization, and covariate sensitivity evaluation. Simulates multi-dose dosing regimens across virtual patient populations and quantifies steady-state target attainment alongside covariate exposure ratios.

---

## Core Architecture & Capabilities

1. **Compiled C++ ODE & Covariate Model (`model/poppk_2cmt.cpp`)**
   - Two-compartment disposition model with first-order absorption ($k_a$), central and peripheral distribution volumes, and clearance solved in compiled C++ via `{mrgsolve}`.
   - Incorporates allometric body weight scaling on clearances and volumes alongside renal function ($eGFR$) scaling on elimination, with inter-individual variability ($\Omega$) and proportional/additive residual error ($\Sigma$).

2. **Multi-Regimen Target Attainment (`R/01_simulate_regimens.R`)**
   - Simulates multi-dose steady-state concentration-time trajectories across virtual cohorts ($n = 500$ subjects per regimen).
   - Evaluates dosing schedules (e.g., QD, BID, and loading-dose + maintenance regimens) against target efficacy exposure thresholds ($C_{\min,ss}$) and safety ceilings ($C_{\max,ss}$).

3. **Covariate Sensitivity Forest Analysis (`R/02_covariate_forest.R`)**
   - Quantifies steady-state $\text{AUC}_{ss}$ and $C_{\max,ss}$ fold-change ratios (Median, P10, P90) across body weight strata and renal impairment groups relative to a reference patient profile.
   - Generates summary tables and forest/VPC visuals (`R/03_generate_plots.R`) to support dose-adjustment decisions.

---

## Repository Structure

    ├── model/
    │   └── poppk_2cmt.cpp             # Compiled mrgsolve C++ ODE & covariate block
    ├── R/
    │   ├── 01_simulate_regimens.R     # Multi-dose virtual population simulation
    │   ├── 02_covariate_forest.R      # Covariate steady-state exposure ratios
    │   └── 03_generate_plots.R        # Concentration-time & forest plot generator
    ├── tests/
    │   └── testthat/
    │       └── test-poppk.R           # Automated C++ ODE & dose-linearity unit tests
    ├── outputs/
    │   ├── tables/                    # Target attainment & covariate ratio CSVs
    │   └── figures/                   # Generated simulation & forest plots
    ├── renv.lock                      # Deterministic package & hash lockfile
    ├── run_simulation.R               # Master simulation pipeline entry point
    └── run_validation.R               # Automated FDA CSA verification runner

---

## Quick Start

### Prerequisites
- **R** ($\ge 4.3.0$) and a working C++ compiler toolchain (`Rtools` on Windows)
- Required R packages: `mrgsolve`, `dplyr`, `tibble`, `ggplot2`

### Execution
Compile the model, run virtual cohort simulations, and export summary tables and plots from the repository root:

    source("run_simulation.R")

---

## Validation & Reproducibility (FDA CSA Alignment)

Designed for Model-Informed Drug Development (MIDD) and dose-justification workflows under FDA Computer Software Assurance (CSA) principles:

1. **Deterministic Dependency Locking (`{renv}`)**
   - Exact R package versions and cryptographic source hashes are locked in `renv.lock`.
   - Restore the exact verified environment on any machine:
     ```r
     renv::restore()
     ```

2. **Automated Unit Verification (`{testthat}`)**
   - C++ ODE compilation, deterministic dose-proportionality scaling under zero inter-individual variability, and non-negative concentration invariants are verified under `tests/testthat/`.
   - Execute the full verification suite in one command:
     ```r
     source("run_validation.R")
     ```