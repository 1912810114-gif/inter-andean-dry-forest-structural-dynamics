# ==============================================================================
# Phase 7 (Stage 7.3): Quantile Regression (tau = 0.10, 0.50, 0.90)
# ==============================================================================
# Project: Upscaling decadal structural degradation in Vachellia macracantha-
#          dominated inter-Andean dry forests (2016–2025).
#
# Description:
#   Evaluates heterogeneous effects of anthropogenic and topographic drivers
#   across the lower (tau = 0.10), median (tau = 0.50), and upper (tau = 0.90)
#   tails of 2025 forest structure (n = 2,000 thinned points):
#     1. Fits multivariable quantile regressions (DIST_ROAD + DIST_URBAN +
#        Slope + Elevation) with bootstrapped standard errors (R = 200).
#     2. Exports parameter estimates, t-statistics, and p-values to CSV.
#     3. Generates a 600 dpi three-panel figure showing marginal quantile
#        trajectories along distance to roads stratified by forest status.
#
# Inputs:
#   - data/processed/Stratified_Sample_2000pts_Phase7.csv
#
# Outputs:
#   - outputs/tables/Table_Phase7_3_QuantileReg.csv
#   - outputs/figures/Fig_7_2_Quantile_Regression_600dpi.png
# ==============================================================================

library(tidyverse)
library(quantreg)
library(patchwork)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
set.seed(42)

# ==============================================================================
# 1. LOAD SPATIALLY STRATIFIED SAMPLE (n = 2,000, >= 100 m SPACING)
# ==============================================================================
input_path <- "Stratified_Sample_2000pts_Phase7.csv"
if (!file.exists(input_path)) {
  stop("Input dataset not found at: ", input_path)
}

raw_df <- read_csv(input_path, show_col_types = FALSE)
if (ncol(raw_df) == 1) {
  raw_df <- read_delim(input_path, delim = ";", show_col_types = FALSE)
}

df <- raw_df %>%
  rename_with(trimws) %>%
  mutate(
    Forest_Status = factor(Forest_Status, levels = c("Persistent", "Lost"))
  )

taus <- c(0.10, 0.50, 0.90)

# ==============================================================================
# 2. MULTIVARIABLE QUANTILE REGRESSION WITH BOOTSTRAP SEs (R = 200)
# ==============================================================================
run_rq_stage3 <- function(response_var, label, boot_reps = 200) {
  f_rq <- as.formula(
    paste(response_var, "~ DIST_ROAD + DIST_URBAN + Slope + Elevation")
  )
  
  res_list <- lapply(taus, function(t) {
    fit <- rq(f_rq, tau = t, data = df)
    s <- summary(fit, se = "boot", R = boot_reps)
    as.data.frame(s$coefficients) %>%
      rownames_to_column("Predictor") %>%
      mutate(Tau = t, Variable = label)
  })
  
  df_rq <- bind_rows(res_list)
  
  cat("\n======================================================================\n")
  cat("MULTIVARIABLE QUANTILE REGRESSION FOR:", label, "\n")
  cat("======================================================================\n")
  print(
    df_rq %>%
      filter(Predictor != "(Intercept)") %>%
      select(Predictor, Tau, Value, `Std. Error`, `t value`, `Pr(>|t|)`)
  )
  
  return(df_rq)
}

rq_BA <- run_rq_stage3("BA_2025", "BA_2025")
rq_CC <- run_rq_stage3("CC_2025", "CC_2025")
rq_H  <- run_rq_stage3("H_2025",  "H_2025")

# Export consolidated quantile regression table
bind_rows(rq_BA, rq_CC, rq_H) %>%
  write_csv("outputs/tables/Table_Phase7_3_QuantileReg.csv")

# ==============================================================================
# 3. MULTIPANEL FIGURE 7.2: BIVARIATE QUANTILE TRAJECTORIES VS. ROAD DISTANCE
# ==============================================================================
pub_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5),
    legend.position = "bottom"
  )

plot_quantile_panel <- function(y_var, panel_title, y_label) {
  ggplot(df, aes(x = DIST_ROAD, y = .data[[y_var]])) +
    geom_point(aes(color = Forest_Status), alpha = 0.25, size = 1) +
    # Marginal bivariate quantile lines across DIST_ROAD for visual reference
    geom_quantile(
      quantiles = taus,
      aes(linetype = factor(after_stat(quantile))),
      color = "black",
      linewidth = 0.85
    ) +
    scale_color_manual(values = c("Persistent" = "#1b9e77", "Lost" = "#d95f02")) +
    labs(
      title = panel_title,
      x = "Distance to roads (m)",
      y = y_label,
      color = "Forest Status",
      linetype = "Quantile (tau)"
    ) +
    pub_theme
}

q1 <- plot_quantile_panel("BA_2025", "(a) Basal Area (BA)",   "BA (m²/ha)")
q2 <- plot_quantile_panel("CC_2025", "(b) Canopy Cover (CC)", "CC (%)")
q3 <- plot_quantile_panel("H_2025",  "(c) Total Height (H)",  "Height (m)")

fig_rq <- (q1 + q2 + q3) +
  plot_layout(guides = "collect") +
  plot_annotation(theme = theme(legend.position = "bottom"))

ggsave(
  "outputs/figures/Fig_7_2_Quantile_Regression_600dpi.png",
  fig_rq,
  width = 12,
  height = 4.8,
  dpi = 600
)

cat("\n[OK] Stage 7.3 completed. Table and 600 dpi figure exported to 'outputs/'.\n")

