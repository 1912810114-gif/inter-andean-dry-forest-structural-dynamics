

# ==============================================================================
# Phase 7 (Stage 7.2): Generalized Additive Models (GAM) with Spatial Control
# ==============================================================================
# Project: Upscaling decadal structural degradation in Vachellia macracantha-
#          dominated inter-Andean dry forests (2016–2025).
#
# Description:
#   Models nonlinear anthropogenic and topographic effects on 2025 forest
#   structure and decadal Basal Area trend (BA_SensSlope) while explicitly
#   accounting for spatial autocorrelation via a bivariate tensor product
#   smooth te(X_km, Y_km):
#     1. Fits REML Generalized Additive Models (Gamma-log for 2025 structural
#        states; Gaussian for BA_SensSlope) across n = 2,000 thinned points.
#     2. Evaluates residual spatial autocorrelation via global Moran's I
#        (inverse-distance weights on deviance residuals).
#     3. Exports smooth-term summaries, Moran's I diagnostics, and a 600 dpi
#        four-panel partial-effect figure with link-scale 95% confidence bands.
#
# Inputs:
#   - data/processed/Stratified_Sample_2000pts_Phase7.csv
#
# Outputs:
#   - outputs/tables/Table_Phase7_2_GAM_Summary.csv
#   - outputs/tables/Table_Phase7_2_Moran_I.csv
#   - outputs/figures/Fig_7_1_GAM_Multipanel_600dpi.png
# ==============================================================================

library(tidyverse)
library(mgcv)
library(ape)
library(patchwork)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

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
    Forest_Status = factor(Forest_Status, levels = c("Persistent", "Lost")),
    BA_2025_pos = pmax(BA_2025, 0.01),
    CC_2025_pos = pmax(CC_2025, 0.01),
    H_2025_pos  = pmax(H_2025, 0.01),
    X_km = (UTM_X - mean(UTM_X)) / 1000,
    Y_km = (UTM_Y - mean(UTM_Y)) / 1000
  )

# ==============================================================================
# 2. INVERSE-DISTANCE MATRIX FOR RESIDUAL MORAN'S I
# ==============================================================================
dist_mat <- as.matrix(dist(cbind(df$X_km, df$Y_km)))
inv_dist <- 1 / dist_mat
diag(inv_dist) <- 0
inv_dist[!is.finite(inv_dist)] <- 0

# ==============================================================================
# 3. FIT SPATIAL GAMS (REML) AND EVALUATE RESIDUAL AUTOCORRELATION
# ==============================================================================
run_gam_stage2 <- function(response_var, label, family_obj = Gamma(link = "log")) {
  cat("\n======================================================================\n")
  cat("SPATIAL GAM WITH te(X_km, Y_km) FOR:", label, "\n")
  cat("======================================================================\n")
  
  f_gam <- as.formula(paste(
    response_var,
    "~ s(DIST_ROAD, k = 5) + s(DIST_URBAN, k = 5) + s(Slope, k = 5) + s(Elevation, k = 5) + te(X_km, Y_km)"
  ))
  
  m_gam <- gam(f_gam, data = df, family = family_obj, method = "REML")
  sm <- summary(m_gam)
  print(sm)
  
  # Evaluate residual spatial autocorrelation using Moran's I
  moran <- Moran.I(residuals(m_gam, type = "deviance"), inv_dist)
  cat(sprintf(
    "\n>>> Residual Moran's I (%s): Obs = %.4f | Exp = %.4f | p = %.4e\n",
    label, moran$observed, moran$expected, moran$p.value
  ))
  
  s_tab <- as.data.frame(sm$s.table) %>%
    rownames_to_column("Smooth_Term") %>%
    mutate(
      Variable = label,
      Dev_Explained_pct = round(sm$dev.expl * 100, 2),
      R2_adj = round(sm$r.sq, 4),
      AIC = round(AIC(m_gam), 2)
    )
  
  m_tab <- tibble(
    Variable = label,
    Dev_Explained_pct = round(sm$dev.expl * 100, 2),
    R2_adj = round(sm$r.sq, 4),
    AIC = round(AIC(m_gam), 2),
    Moran_I_obs = moran$observed,
    Moran_I_exp = moran$expected,
    Moran_p_value = moran$p.value
  )
  
  return(list(model = m_gam, s_tab = s_tab, m_tab = m_tab))
}

res_BA    <- run_gam_stage2("BA_2025_pos",  "BA_2025",      Gamma(link = "log"))
res_CC    <- run_gam_stage2("CC_2025_pos",  "CC_2025",      Gamma(link = "log"))
res_H     <- run_gam_stage2("H_2025_pos",   "H_2025",       Gamma(link = "log"))
res_BAslp <- run_gam_stage2("BA_SensSlope", "BA_SensSlope", gaussian())

# Export consolidated Stage 7.2 tables
bind_rows(res_BA$s_tab, res_CC$s_tab, res_H$s_tab, res_BAslp$s_tab) %>%
  write_csv("outputs/tables/Table_Phase7_2_GAM_Summary.csv")

bind_rows(res_BA$m_tab, res_CC$m_tab, res_H$m_tab, res_BAslp$m_tab) %>%
  write_csv("outputs/tables/Table_Phase7_2_Moran_I.csv")

# ==============================================================================
# 4. MULTIPANEL FIGURE 7.1: NONLINEAR PARTIAL EFFECTS (LINK-SCALE 95% CIs)
# ==============================================================================
predict_partial_effect <- function(mod_gam, var_name, n_pts = 150) {
  grid <- tibble(
    DIST_ROAD  = median(df$DIST_ROAD),
    DIST_URBAN = median(df$DIST_URBAN),
    Slope      = median(df$Slope),
    Elevation  = median(df$Elevation),
    X_km       = median(df$X_km),
    Y_km       = median(df$Y_km)
  ) %>%
    slice(rep(1, n_pts))
  
  grid[[var_name]] <- seq(min(df[[var_name]]), max(df[[var_name]]), length.out = n_pts)
  
  # Predict on link scale and back-transform to guarantee strictly positive CIs
  pr <- predict(mod_gam, newdata = grid, type = "link", se.fit = TRUE)
  inv_link <- mod_gam$family$linkinv
  
  grid %>%
    mutate(
      fit = inv_link(pr$fit),
      lwr = inv_link(pr$fit - 1.96 * pr$se.fit),
      upr = inv_link(pr$fit + 1.96 * pr$se.fit)
    )
}

pub_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5)
  )

p1 <- ggplot(predict_partial_effect(res_BA$model, "DIST_ROAD"), aes(DIST_ROAD, fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#2b8cbe", alpha = 0.2) +
  geom_line(color = "#08519c", linewidth = 1) +
  labs(
    title = "(a) Basal Area vs. Distance to Roads",
    x = "Distance to roads (m)",
    y = "Predicted BA (m²/ha)"
  ) +
  pub_theme

p2 <- ggplot(predict_partial_effect(res_H$model, "DIST_ROAD"), aes(DIST_ROAD, fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#31a354", alpha = 0.2) +
  geom_line(color = "#006d2c", linewidth = 1) +
  labs(
    title = "(b) Total Height vs. Distance to Roads",
    x = "Distance to roads (m)",
    y = "Predicted Height (m)"
  ) +
  pub_theme

p3 <- ggplot(predict_partial_effect(res_BA$model, "Elevation"), aes(Elevation, fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#2b8cbe", alpha = 0.2) +
  geom_line(color = "#08519c", linewidth = 1) +
  labs(
    title = "(c) Basal Area vs. Elevation",
    x = "Elevation (m a.s.l.)",
    y = "Predicted BA (m²/ha)"
  ) +
  pub_theme

p4 <- ggplot(predict_partial_effect(res_CC$model, "Elevation"), aes(Elevation, fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#d95f0e", alpha = 0.2) +
  geom_line(color = "#993404", linewidth = 1) +
  labs(
    title = "(d) Canopy Cover vs. Elevation",
    x = "Elevation (m a.s.l.)",
    y = "Predicted CC (%)"
  ) +
  pub_theme

fig_gam <- (p1 + p2) / (p3 + p4) +
  plot_annotation(
    title = "Nonlinear Partial Effects (GAM with Spatial Control te(X, Y))",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )

ggsave(
  "outputs/figures/Fig_7_1_GAM_Multipanel_600dpi.png",
  fig_gam,
  width = 10,
  height = 8,
  dpi = 600
)

cat("\n[OK] Stage 7.2 completed. Tables and 600 dpi figure exported to 'outputs/'.\n")
