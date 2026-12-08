

# ==============================================================================
# Phase 7 (Stage 7.1): Multicollinearity Check (VIF) and Multimodel GLM
# ==============================================================================
# Project: Upscaling decadal structural degradation in Vachellia macracantha-
#          dominated inter-Andean dry forests (2016–2025).
#
# Description:
#   Evaluates linear parametric effects of anthropogenic and topographic drivers
#   on 2025 forest structure across the spatially thinned sample (n = 2,000,
#   minimum spacing >= 100 m):
#     1. Checks predictor multicollinearity via Variance Inflation Factors (VIF).
#     2. Fits full Gamma-log Generalized Linear Models (GLMs) for Basal Area
#        (BA), Canopy Cover (CC), and Total Height (H).
#     3. Performs exhaustive AICc multimodel selection (MuMIn::dredge) and
#        exports all candidate models plus full/best model coefficients.
#     4. Generates a 600 dpi diagnostic figure (Residuals vs. Fitted & Q-Q).
#
# Inputs:
#   - data/processed/Stratified_Sample_2000pts_Phase7.csv
#
# Outputs:
#   - outputs/tables/Table_Phase7_1_VIF_Check.csv
#   - outputs/tables/Table_S1_GLM_Candidates_{BA,CC,H}_2025.csv
#   - outputs/tables/Table_Phase7_1_GLM_Coefs_{BA,CC,H}_2025.csv
#   - outputs/figures/Fig_S1_GLM_Diagnostics_600dpi.png
# ==============================================================================

library(tidyverse)
library(car)
library(MuMIn)
library(broom)

# Ensure na.fail is set as required by MuMIn::dredge() and restored on exit
old_na_action <- getOption("na.action")
options(na.action = "na.fail")
on.exit(options(na.action = old_na_action), add = TRUE)

# Create standardized output directories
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
    # Strictly positive floor (0.01) required for Gamma distribution with log link
    BA_2025_pos = pmax(BA_2025, 0.01),
    CC_2025_pos = pmax(CC_2025, 0.01),
    H_2025_pos  = pmax(H_2025, 0.01),
    # Centered UTM coordinates in kilometers for downstream spatial modeling
    X_km = (UTM_X - mean(UTM_X)) / 1000,
    Y_km = (UTM_Y - mean(UTM_Y)) / 1000
  )

# ==============================================================================
# 2. MULTICOLLINEARITY VERIFICATION (VIF < 5)
# ==============================================================================
mod_vif <- lm(BA_2025 ~ DIST_ROAD + DIST_URBAN + Slope + Elevation, data = df)
vif_vals <- vif(mod_vif)

cat("\n=== PREDICTOR MULTICOLLINEARITY CHECK (VIF) ===\n")
print(round(vif_vals, 4))

tibble(
  Predictor = names(vif_vals),
  VIF = as.numeric(vif_vals)
) %>%
  write_csv("outputs/tables/Table_Phase7_1_VIF_Check.csv")

# ==============================================================================
# 3. GAMMA-LOG GLM FITTING AND AICc MULTIMODEL SELECTION
# ==============================================================================
run_glm_stage1 <- function(response_var, label) {
  cat("\n======================================================================\n")
  cat("GAMMA GLM (link = log) FOR:", label, "\n")
  cat("======================================================================\n")
  
  f_glm <- as.formula(
    paste(response_var, "~ DIST_ROAD + DIST_URBAN + Slope + Elevation")
  )
  m_full <- glm(f_glm, data = df, family = Gamma(link = "log"))
  
  # Exhaustive candidate model ranking by AICc (Supplementary Material)
  dredge_table <- dredge(m_full, rank = "AICc")
  write_csv(
    as.data.frame(dredge_table),
    paste0("outputs/tables/Table_S1_GLM_Candidates_", label, ".csv")
  )
  
  cat("--- Top 5 Candidate Models (AICc) ---\n")
  print(head(dredge_table, 5))
  
  # Best-supported model (delta AICc == 0)
  m_best <- get.models(dredge_table, subset = 1)[[1]]
  cat("\n--- Best Model Coefficients ---\n")
  print(summary(m_best)$coefficients)
  
  dev_exp <- (1 - (m_best$deviance / m_best$null.deviance)) * 100
  cat(
    sprintf(
      "Deviance explained (Pseudo-R2): %.2f%% | AICc: %.2f\n",
      dev_exp, AICc(m_best)
    )
  )
  
  # Export full and best model parameter estimates with 95% CIs
  coef_summary <- bind_rows(
    suppressMessages(tidy(m_full, conf.int = TRUE)) %>%
      mutate(Model = "Full", Response = label, Deviance_Explained_pct = NA_real_),
    suppressMessages(tidy(m_best, conf.int = TRUE)) %>%
      mutate(Model = "Best_AICc", Response = label, Deviance_Explained_pct = round(dev_exp, 2))
  )
  
  write_csv(
    coef_summary,
    paste0("outputs/tables/Table_Phase7_1_GLM_Coefs_", label, ".csv")
  )
  
  return(m_best)
}

glm_BA <- run_glm_stage1("BA_2025_pos", "BA_2025")
glm_CC <- run_glm_stage1("CC_2025_pos", "CC_2025")
glm_H  <- run_glm_stage1("H_2025_pos", "H_2025")

# ==============================================================================
# 4. SUPPLEMENTARY GLM DIAGNOSTIC FIGURE (600 DPI)
# ==============================================================================
plot_glm_diagnostics <- function() {
  par(mfrow = c(3, 2), mar = c(4.5, 4.2, 2.5, 1.2))
  plot(glm_BA, which = 1, main = "BA: Residuals vs. Fitted", caption = "", sub.caption = "")
  plot(glm_BA, which = 2, main = "BA: Normal Q-Q",           caption = "", sub.caption = "")
  plot(glm_CC, which = 1, main = "CC: Residuals vs. Fitted", caption = "", sub.caption = "")
  plot(glm_CC, which = 2, main = "CC: Normal Q-Q",           caption = "", sub.caption = "")
  plot(glm_H,  which = 1, main = "H: Residuals vs. Fitted",  caption = "", sub.caption = "")
  plot(glm_H,  which = 2, main = "H: Normal Q-Q",            caption = "", sub.caption = "")
}

png(
  filename = "outputs/figures/Fig_S1_GLM_Diagnostics_600dpi.png",
  width = 8,
  height = 6,
  units = "in",
  res = 600
)
plot_glm_diagnostics()
dev.off()

cat("\n[OK] Stage 7.1 completed. Tables and 600 dpi diagnostics exported to 'outputs/'.\n")

