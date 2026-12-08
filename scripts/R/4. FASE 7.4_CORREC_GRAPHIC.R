
# ==============================================================================
# Phase 6 & Phase 7: Publication Figures (600 DPI) and Trajectory Metrics
# ==============================================================================
# Project: Upscaling decadal structural degradation in Vachellia macracantha-
#          dominated inter-Andean dry forests (2016–2025).
#
# Description:
#   Generates final publication-grade figures (600 dpi) and supporting
#   non-parametric trajectory statistics across Phases 6 and 7:
#     1. Figure 7.2 (v2): Quantile regression trends against dominant drivers
#        (Elevation for BA and CC; Distance to Roads for H) across n = 2,000
#        spatially thinned points.
#     2. Figure 6.2: Two-panel synthesis combining (a) an alluvial flow diagram
#        across elevation belts, road-proximity strata, and forest status, and
#        (b) 2016 -> 2025 structural trajectory vectors (Basal Area vs. Height).
#     3. Exports contingency associations (Chi-square & Cramer's V), alluvial
#        cell proportions, and paired Wilcoxon signed-rank trajectory tests.
#
# Inputs:
#   - data/processed/Stratified_Sample_2000pts_Phase7.csv
#   - data/processed/Pixel_Trajectories_For_R.csv
#
# Outputs:
#   - outputs/figures/Fig_7_2_Quantile_Regression_v2_600dpi.png
#   - outputs/figures/Fig_6_2_Alluvial_and_2D_Trajectories_600dpi.png
#   - outputs/tables/Table_Phase6_Alluvial_Associations.csv
#   - outputs/tables/Table_Phase6_Alluvial_Metrics_Fig6_2a.csv
#   - outputs/tables/Table_Phase6_Trajectory_Vectors_Fig6_2b.csv
# ==============================================================================

library(tidyverse)
library(quantreg)
library(patchwork)
library(ggalluvial)
library(ggrepel)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
set.seed(42)

# ==============================================================================
# 1. HELPER FUNCTIONS AND SHARED GRAPHICAL THEME
# ==============================================================================
read_csv_safe <- function(path) {
  if (!file.exists(path)) {
    stop("Required dataset not found at: ", path)
  }
  
  raw <- read_csv(path, show_col_types = FALSE)
  if (ncol(raw) == 1) {
    raw <- read_delim(path, delim = ";", show_col_types = FALSE)
  }
  raw <- raw %>% rename_with(trimws)
  
  # Harmonize legacy Spanish status labels ('Persistente'/'Perdido') if present
  if ("Estado_Bosque" %in% names(raw) && !"Forest_Status" %in% names(raw)) {
    raw <- raw %>%
      mutate(Forest_Status = dplyr::case_match(
        trimws(Estado_Bosque),
        "Persistente" ~ "Persistent",
        "Perdido"     ~ "Lost",
        .default      = trimws(Estado_Bosque)
      ))
  } else if ("Forest_Status" %in% names(raw)) {
    raw <- raw %>%
      mutate(Forest_Status = dplyr::case_match(
        trimws(Forest_Status),
        "Persistente" ~ "Persistent",
        "Perdido"     ~ "Lost",
        .default      = trimws(Forest_Status)
      ))
  }
  
  raw %>%
    mutate(Forest_Status = factor(Forest_Status, levels = c("Persistent", "Lost")))
}

add_landscape_strata <- function(data) {
  data %>%
    mutate(
      Elev_Stratum = cut(
        Elevation,
        breaks = c(-Inf, 2400, 2500, 2600, Inf),
        labels = c("<2,400 m", "2,400–2,500 m", "2,500–2,600 m", ">2,600 m")
      ),
      Road_Stratum = cut(
        DIST_ROAD,
        breaks = c(-1, 100, 250, 500, Inf),
        labels = c("0–100 m", "100–250 m", "250–500 m", ">500 m")
      )
    )
}

pub_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5),
    plot.subtitle = element_text(size = 9.5, color = "grey30"),
    strip.background = element_rect(fill = "grey95"),
    legend.position = "bottom"
  )

status_colors <- c("Persistent" = "#1b9e77", "Lost" = "#d95f02")

# ==============================================================================
# 2. FIGURE 7.2 (v2): QUANTILE REGRESSION AGAINST DOMINANT PREDICTORS
# ==============================================================================
df_f7 <- read_csv_safe("Stratified_Sample_2000pts_Phase7.csv") %>%
  add_landscape_strata()

taus_full <- c(0.10, 0.50, 0.90)

q1 <- ggplot(df_f7, aes(Elevation, BA_2025)) +
  geom_point(aes(color = Forest_Status), alpha = 0.25, size = 1) +
  geom_quantile(
    quantiles = taus_full,
    aes(linetype = factor(after_stat(quantile))),
    color = "black",
    linewidth = 0.85
  ) +
  scale_color_manual(values = status_colors) +
  labs(
    title = "(a) Basal Area vs. Elevation",
    x = "Elevation (m a.s.l.)",
    y = "BA (m²/ha)",
    color = "Forest Status",
    linetype = "Quantile (tau)"
  ) +
  pub_theme

# Note: tau = 0.10 omitted in CC due to zero-floor boundary convergence
q2 <- ggplot(df_f7, aes(Elevation, CC_2025)) +
  geom_point(aes(color = Forest_Status), alpha = 0.25, size = 1) +
  geom_quantile(
    quantiles = c(0.50, 0.90),
    aes(linetype = factor(after_stat(quantile))),
    color = "black",
    linewidth = 0.85
  ) +
  scale_color_manual(values = status_colors) +
  labs(
    title = "(b) Canopy Cover vs. Elevation",
    x = "Elevation (m a.s.l.)",
    y = "CC (%)",
    color = "Forest Status",
    linetype = "Quantile (tau)"
  ) +
  pub_theme

q3 <- ggplot(df_f7, aes(DIST_ROAD, H_2025)) +
  geom_point(aes(color = Forest_Status), alpha = 0.25, size = 1) +
  geom_quantile(
    quantiles = taus_full,
    aes(linetype = factor(after_stat(quantile))),
    color = "black",
    linewidth = 0.85
  ) +
  scale_color_manual(values = status_colors) +
  labs(
    title = "(c) Total Height vs. Distance to Roads",
    x = "Distance to roads (m)",
    y = "Height (m)",
    color = "Forest Status",
    linetype = "Quantile (tau)"
  ) +
  pub_theme

fig_7_2 <- (q1 + q2 + q3) +
  plot_layout(guides = "collect") +
  plot_annotation(theme = theme(legend.position = "bottom"))

ggsave(
  "outputs/figures/Fig_7_2_Quantile_Regression_v2_600dpi.png",
  fig_7_2,
  width = 12.5,
  height = 4.8,
  dpi = 600
)

# ==============================================================================
# 3. FIGURE 6.2: ALLUVIAL FLOW + 2016 -> 2025 TRAJECTORY VECTORS (BA vs. H)
# ==============================================================================
df_f6 <- read_csv_safe("Pixel_Trajectories_For_R.csv") %>%
  add_landscape_strata()

# Panel (a): Alluvial Plot (Proportional landscape sample n = 2,000)
df_alluvial <- df_f7 %>%
  count(Elev_Stratum, Road_Stratum, Forest_Status)

p_alluvial <- ggplot(
  df_alluvial,
  aes(axis1 = Elev_Stratum, axis2 = Road_Stratum, axis3 = Forest_Status, y = n)
) +
  geom_alluvium(aes(fill = Forest_Status), width = 1 / 12, alpha = 0.78) +
  geom_stratum(width = 1 / 5, fill = "grey97", color = "grey30", linewidth = 0.5) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.0, fontface = "bold") +
  scale_x_discrete(
    limits = c("Elevation Belt", "Road Distance", "Status (2016–2025)"),
    expand = c(0.12, 0.05)
  ) +
  scale_fill_manual(values = status_colors, name = "Forest Status") +
  labs(
    title = "(a) Forest Loss and Persistence Flow Across Elevation and Roads",
    subtitle = "Proportional landscape sample (n = 2,000; spacing >= 100 m)",
    y = "Number of sample points"
  ) +
  pub_theme +
  theme(panel.grid = element_blank())

# Panel (b): 2016 -> 2025 Trajectory Vectors (BA vs. H)
vector_table <- df_f6 %>%
  group_by(Elev_Stratum, Forest_Status) %>%
  summarise(
    n           = n(),
    p_Wilcox_BA = suppressWarnings(wilcox.test(BA_2025, BA_2016, paired = TRUE, exact = FALSE)$p.value),
    p_Wilcox_H  = suppressWarnings(wilcox.test(H_2025,  H_2016,  paired = TRUE, exact = FALSE)$p.value),
    BA_16       = mean(BA_2016, na.rm = TRUE),
    BA_25       = mean(BA_2025, na.rm = TRUE),
    Delta_BA    = BA_25 - BA_16,
    H_16        = mean(H_2016,  na.rm = TRUE),
    H_25        = mean(H_2025,  na.rm = TRUE),
    Delta_H     = H_25 - H_16,
    .groups     = "drop"
  )

p_traj_2d <- ggplot(vector_table) +
  geom_segment(
    aes(x = BA_16, y = H_16, xend = BA_25, yend = H_25, color = Forest_Status),
    arrow = arrow(length = unit(0.22, "cm"), type = "closed"),
    linewidth = 1.0
  ) +
  geom_point(aes(x = BA_16, y = H_16, color = Forest_Status), size = 2.2, shape = 16) +
  geom_text_repel(
    aes(x = BA_25, y = H_25, label = Elev_Stratum, color = Forest_Status),
    size = 3.1,
    fontface = "bold",
    show.legend = FALSE,
    box.padding = 0.35
  ) +
  scale_color_manual(values = status_colors, name = "Forest Status") +
  labs(
    title = "(b) Structural Trajectories 2016 → 2025 (BA vs. H)",
    subtitle = "Circle = 2016; arrowhead = 2025 by elevation belt",
    x = "Mean Basal Area (m²/ha)",
    y = "Mean Total Height (m)"
  ) +
  pub_theme

fig_6_2 <- (p_alluvial + p_traj_2d) +
  plot_layout(widths = c(1.15, 1), guides = "collect") +
  plot_annotation(theme = theme(legend.position = "bottom"))

ggsave(
  "outputs/figures/Fig_6_2_Alluvial_and_2D_Trajectories_600dpi.png",
  fig_6_2,
  width = 13,
  height = 5.8,
  dpi = 600
)

# ==============================================================================
# 4. SUPPORTING STATISTICAL METRICS FOR FIGURE 6.2
# ==============================================================================
cramer_v <- function(tab, gradient_label) {
  chi <- suppressWarnings(chisq.test(tab))
  v <- sqrt(as.numeric(chi$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
  tibble(
    Gradient = gradient_label,
    Chi2 = round(as.numeric(chi$statistic), 4),
    df = as.integer(chi$parameter),
    p_value = chi$p.value,
    Cramers_V = round(v, 4)
  )
}

cat("\n=== 1. ALLUVIAL GRAPH CONTINGENCY ASSOCIATIONS (n = 2,000) ===\n")
assoc_table <- bind_rows(
  cramer_v(table(df_f7$Elev_Stratum, df_f7$Forest_Status), "Elevation_Stratum"),
  cramer_v(table(df_f7$Road_Stratum, df_f7$Forest_Status), "Road_Distance_Stratum")
)
write_csv(assoc_table, "outputs/tables/Table_Phase6_Alluvial_Associations.csv")
print(assoc_table)

flow_table <- df_f7 %>%
  count(Elev_Stratum, Road_Stratum, Forest_Status) %>%
  group_by(Elev_Stratum, Road_Stratum) %>%
  mutate(
    Total_Cell  = sum(n),
    Pct_In_Cell = round(n / Total_Cell * 100, 2)
  ) %>%
  ungroup()

write_csv(flow_table, "outputs/tables/Table_Phase6_Alluvial_Metrics_Fig6_2a.csv")
print(flow_table %>% filter(Forest_Status == "Lost") %>% arrange(desc(Pct_In_Cell)))

cat("\n=== 2. 2016 -> 2025 TRAJECTORY VECTORS (PAIRED WILCOXON SIGNED-RANK) ===\n")
vector_table_export <- vector_table %>%
  rename(BA_2016 = BA_16, BA_2025 = BA_25, H_2016 = H_16, H_2025 = H_25) %>%
  select(
    Elev_Stratum, Forest_Status, n,
    BA_2016, BA_2025, Delta_BA, p_Wilcox_BA,
    H_2016, H_2025, Delta_H, p_Wilcox_H
  )

write_csv(vector_table_export, "outputs/tables/Table_Phase6_Trajectory_Vectors_Fig6_2b.csv")
print(vector_table_export %>% mutate(across(where(is.numeric) & !matches("^n$|^p_"), ~ round(., 4))))

cat("\n[OK] Publication figures (Fig 7.2 v2 & Fig 6.2) and metrics exported to 'outputs/'.\n")

