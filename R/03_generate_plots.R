# Purpose: Generate publication-ready PK ribbon profiles and covariate forest plots

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

generate_pk_plots <- function(sims_df, forest_df, fig_dir = "outputs/figures") {
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  message("[03_generate_plots] Rendering high-resolution PK figures...")
  
  # 1. Concentration-Time Ribbon Plot (Days 1 to 14)
  summary_ts <- sims_df %>%
    group_by(ARM, time) %>%
    summarise(
      Med = median(IPRED),
      P10 = quantile(IPRED, 0.10),
      P90 = quantile(IPRED, 0.90),
      .groups = "drop"
    )
  
  p_pk <- ggplot(summary_ts, aes(x = time / 24, y = Med, color = ARM, fill = ARM)) +
    geom_ribbon(aes(ymin = P10, ymax = P90), alpha = 0.18, color = NA) +
    geom_line(linewidth = 0.9) +
    geom_hline(yintercept = 0.8, linetype = "dashed", color = "#1b7837", linewidth = 0.7) +
    geom_hline(yintercept = 6.5, linetype = "dashed", color = "#b2182b", linewidth = 0.7) +
    annotate("text", x = 13.8, y = 0.95, label = "Min Efficacy (0.8 mg/L)", hjust = 1, size = 3.2, color = "#1b7837") +
    annotate("text", x = 13.8, y = 6.75, label = "Max Safety Ceiling (6.5 mg/L)", hjust = 1, size = 3.2, color = "#b2182b") +
    facet_wrap(~ARM, ncol = 1) +
    scale_x_continuous(breaks = seq(0, 14, by = 2)) +
    labs(
      title = "Population PK Multi-Dose Simulation (N = 500 Virtual Subjects / Arm)",
      subtitle = "Solid line: Population Median IPRED | Shaded band: 80% Prediction Interval (P10–P90)",
      x = "Time After First Dose (Days)",
      y = "Plasma Concentration (mg/L)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "#f0f4f8"),
      strip.text = element_text(face = "bold")
    )
  
  ggsave(file.path(fig_dir, "pk_regimen_profiles.png"), p_pk, width = 9, height = 7.5, dpi = 300)
  
  # 2. Covariate Exposure Forest Plot
  p_forest <- ggplot(forest_df, aes(x = Ratio_Med, y = Subgroup)) +
    annotate("rect", xmin = 0.80, xmax = 1.25, ymin = -Inf, ymax = Inf, fill = "#2b8cbe", alpha = 0.12) +
    geom_vline(xintercept = 1.0, linetype = "solid", color = "grey40") +
    geom_vline(xintercept = c(0.80, 1.25), linetype = "dashed", color = "#2b8cbe") +
    geom_errorbar(aes(xmin = Ratio_P10, xmax = Ratio_P90), orientation = "y", height = 0.22, linewidth = 0.8, color = "#1f4e78") +
    geom_point(size = 3.2, color = "#1f4e78") +
    geom_text(aes(label = sprintf("%.2f [%.2f–%.2f]", Ratio_Med, Ratio_P10, Ratio_P90)),
              vjust = -1.1, size = 3.2, fontface = "bold") +
    scale_x_continuous(limits = c(0.4, 2.8), breaks = seq(0.5, 2.5, by = 0.25)) +
    labs(
      title = "Steady-State Exposure (AUCss) Covariate Sensitivity — 100 mg QD",
      subtitle = "Median Ratio [P10–P90] vs. Reference (70 kg, eGFR 90) | Shaded: 0.80–1.25 No-Effect Bounds",
      x = "Relative Steady-State Exposure Ratio (AUCss / Reference)",
      y = NULL
    ) +
    theme_bw(base_size = 11)
  
  ggsave(file.path(fig_dir, "covariate_forest_plot.png"), p_forest, width = 9, height = 5, dpi = 300)
  message("[03_generate_plots] Saved pk_regimen_profiles.png and covariate_forest_plot.png")
}