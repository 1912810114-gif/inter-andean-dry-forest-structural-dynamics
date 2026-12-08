

# ==============================================================================
# Phase 6: Zonal Trajectories Multipanel Figure (Violin + Boxplot + Dunn-Holm)
# ==============================================================================
# Input : BD_Pixeles_Trayectoria_Corregida.csv
# Output: outputs/figures/Fig_6_1_Zonal_Trajectories_v2_600dpi.png
# ==============================================================================

packages <- c("tidyverse", "patchwork")
new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

library(tidyverse)
library(patchwork)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# Safe CSV reader supporting ',' or ';' delimiters and standardizing status labels
read_csv_safe <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  raw <- read_csv(path, show_col_types = FALSE)
  if (ncol(raw) == 1) {
    raw <- read_delim(path, delim = ";", show_col_types = FALSE)
  }
  raw <- raw %>% rename_with(trimws)
  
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

df_f6 <- read_csv_safe("BD_Pixeles_Trayectoria_Corregida.csv") %>%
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

pub_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5),
    plot.subtitle = element_text(size = 9.5, color = "grey30"),
    legend.position = "none"
  )

status_colors <- c("Persistent" = "#1b9e77", "Lost" = "#d95f02")

# Panel (a): Initial Condition BA 2016 (Persistent vs. Lost)
g1 <- ggplot(df_f6, aes(Forest_Status, BA_2016, fill = Forest_Status)) +
  geom_violin(alpha = 0.25, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.alpha = 0.08, outlier.size = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, fill = "white") +
  annotate(
    "text",
    x = 1.5,
    y = max(df_f6$BA_2016, na.rm = TRUE) * 0.96,
    label = "Mann-Whitney U\np = 3.10e-110",
    size = 3.2,
    fontface = "italic"
  ) +
  scale_fill_manual(values = status_colors) +
  labs(
    title = "(a) Initial Condition 2016 (Basal Area)",
    x = NULL,
    y = "BA 2016 (m²/ha)"
  ) +
  pub_theme

# Panel (b): Decadal Height Rate (Sen's Slope)
g2 <- ggplot(df_f6, aes(Forest_Status, H_Slope, fill = Forest_Status)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_violin(alpha = 0.25, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.alpha = 0.08, outlier.size = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, fill = "white") +
  annotate(
    "text",
    x = 1.5,
    y = max(df_f6$H_Slope, na.rm = TRUE) * 0.90,
    label = "Mann-Whitney U\np = 7.19e-162",
    size = 3.2,
    fontface = "italic"
  ) +
  scale_fill_manual(values = status_colors) +
  labs(
    title = "(b) Decadal Height Rate (Sen's Slope)",
    x = NULL,
    y = "Height Slope (m/yr)"
  ) +
  pub_theme

# Panel (c): Height 2025 by Road Distance (Dunn-Holm post-hoc letters)
road_letters <- tibble(
  Road_Stratum = factor(
    c("0–100 m", "100–250 m", "250–500 m", ">500 m"),
    levels = c("0–100 m", "100–250 m", "250–500 m", ">500 m")
  ),
  y_pos = tapply(df_f6$H_2025, df_f6$Road_Stratum, max, na.rm = TRUE) + 0.06,
  letter = c("a", "b", "c", "d")
)

g3 <- ggplot(df_f6, aes(Road_Stratum, H_2025, fill = Road_Stratum)) +
  geom_violin(alpha = 0.3, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.28, outlier.alpha = 0.08, outlier.size = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.3, fill = "white") +
  geom_text(
    data = road_letters,
    aes(x = Road_Stratum, y = y_pos, label = letter),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_brewer(palette = "YlGnBu") +
  labs(
    title = "(c) Height 2025 by Road Distance (K-W p = 1.91e-41)",
    x = "Distance to roads",
    y = "Height 2025 (m)"
  ) +
  pub_theme

# Panel (d): BA Sen's Slope by Elevation Belt (Dunn-Holm post-hoc letters)
elev_letters <- tibble(
  Elev_Stratum = factor(
    c("<2,400 m", "2,400–2,500 m", "2,500–2,600 m", ">2,600 m"),
    levels = c("<2,400 m", "2,400–2,500 m", "2,500–2,600 m", ">2,600 m")
  ),
  y_pos = tapply(df_f6$BA_Slope, df_f6$Elev_Stratum, max, na.rm = TRUE) * 0.92,
  letter = c("a", "b", "c", "d")
)

g4 <- ggplot(df_f6, aes(Elev_Stratum, BA_Slope, fill = Elev_Stratum)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_violin(alpha = 0.3, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.28, outlier.alpha = 0.08, outlier.size = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.3, fill = "white") +
  geom_text(
    data = elev_letters,
    aes(x = Elev_Stratum, y = y_pos, label = letter),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_brewer(palette = "RdYlGn") +
  labs(
    title = "(d) BA Sen's Slope by Elevation Belt (K-W p < 1e-300)",
    x = "Elevation belt",
    y = "BA Slope (m²/ha/yr)"
  ) +
  pub_theme

fig_6_1_v2 <- (g1 + g2) / (g3 + g4) +
  plot_annotation(
    title = "Decadal Structural Dynamics (2016–2025) by Persistence and Environmental Gradients",
    subtitle = "White diamonds indicate group means; different letters denote significant differences (Dunn-Holm, p < 0.001)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9.5, color = "grey30")
    )
  )

print(fig_6_1_v2)

ggsave(
  "outputs/figures/Fig_6_1_Zonal_Trajectories_v2_600dpi.png",
  fig_6_1_v2,
  width = 11,
  height = 8.5,
  dpi = 600
)

# Console summary of Medians and IQR for manuscript reporting
cat("\n=== MEDIANS AND IQR FOR FIG_6_1_v2 ===\n")
cat("• BA_2016 by Status:\n")
print(df_f6 %>% group_by(Forest_Status) %>% summarise(Med = median(BA_2016, na.rm = TRUE), IQR = IQR(BA_2016, na.rm = TRUE)))

cat("• H_Slope by Status:\n")
print(df_f6 %>% group_by(Forest_Status) %>% summarise(Med = median(H_Slope, na.rm = TRUE), IQR = IQR(H_Slope, na.rm = TRUE)))

cat("• H_2025 by Roads:\n")
print(df_f6 %>% group_by(Road_Stratum) %>% summarise(Med = median(H_2025, na.rm = TRUE), IQR = IQR(H_2025, na.rm = TRUE)))

cat("• BA_Slope by Elevation:\n")
print(df_f6 %>% group_by(Elev_Stratum) %>% summarise(Med = median(BA_Slope, na.rm = TRUE), IQR = IQR(BA_Slope, na.rm = TRUE)))

cat("\n[OK] Fig_6_1_Zonal_Trajectories_v2_600dpi.png exported to 'outputs/figures/'.\n")

