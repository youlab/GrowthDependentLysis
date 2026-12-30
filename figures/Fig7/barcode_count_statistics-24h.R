# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(ggalluvial)
library(vegan)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

data_12_2 <- read.delim("Calibrated-growth_rate-abundance-coculture.txt", header = TRUE, comment.char = "#", check.names = FALSE)

data8_cleaned <- data_12_2 %>%
  mutate(antcon = paste0(ant, concentration)) %>%
  filter(rep <= 3)

# ============================================================
# 2. Define experimental conditions and colors
# ============================================================

control_name <- "Non_treated_dilu0"

antibiotics <- c("Amoxicillin27", "Cefotaxime8", "Cefotaxime14")
group_levels <- c(control_name, antibiotics)
carbon_list <- c("LB", "M9CA")
times <- c(4, 5, 6, 8, 10, 23, 24)
strain_list <- unique(na.omit(data8_cleaned$name))

my_colors <- c(
  "Non_treated_dilu0" = "grey60",
  "Amoxicillin27" = "#41AB5D",
  "Cefotaxime8" = "#D94801",
  "Cefotaxime14" = "#D94801"
)

color_map <- c(
  "Non_treated_dilu0" = "grey60",
  "Amoxicillin27" = "#41AB5D",
  "Cefotaxime8" = "#FD8D3C",
  "Cefotaxime14" = "#FD8D3C"
)

color_58 <- c(
  "#db8d54", "#8f8e98", "#7f8f99", "#82c7db", "#d3847c", "#9fc49b",
           "#c3999d", "#d2c4df", "#3d4f6d", "#a3c8d4", "#c2d2aa", "#6f8288",
           "#dee3ea", "#9b8bb3", "#f2b671", "#2b3b4c", "#8d4025", "#e3d6e3",
           "#3d607e", "#d6a86c", "#cbd9e3", "#aac89c", "#2c2c2d", "#642119",
           "#7692b1", "#e0b36b", "#cae0e0", "#7b8894", "#9dcece", "#eab274",
           "#394254", "#7692b0", "#d7aa6d", "#7aa7d5", "#96c9dd", "#c6b7d7",
           "#f6c89b", "#61883a", "#dc8f35", "#a0cbcf", "#e1b36a", "#89c4de",
           "#394254", "#d6a967", "#728245", "#4c1815", "#ca94aa", "#7db2d8",
           "#dd9948", "#d18980", "#7aadd7", "#67735f", "#631c17", "#f2c296",
           "#b4b6cc", "#b8c2a7", "#7aadd7", "#607080"
)

stopifnot(length(strain_list) <= length(color_58))

color_58 <- setNames(color_58[seq_along(strain_list)], strain_list)

plot_df2 <- data8_cleaned %>%
  filter(antcon %in% group_levels, time %in% times)

# ============================================================
# 3. Common plot themes
# ============================================================

theme_common <- theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(), strip.text = element_text(color = "black", size = 16), axis.text = element_text(color = "black", size = 16), axis.title = element_text(color = "black", size = 16), legend.position = "right")

theme_diversity <- theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 20), axis.title = element_text(size = 20), plot.title = element_text(hjust = 0.5, size = 20), legend.position = "right")

theme_composition <- theme_minimal(base_size = 16) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = "black", fill = "transparent"), axis.text = element_text(size = 15, color = "black"), axis.title = element_text(size = 16, color = "black"), legend.text = element_text(size = 11, color = "black"), legend.position = "right")

# ============================================================
# 4. Calculate Shannon diversity and richness
# ============================================================

shannon_index <- function(p) {
  if (any(!is.finite(p)) || any(p < 0) || sum(p) <= 0) return(NA_real_)
  p <- p / sum(p)
  p <- p[p > 0]
  -sum(p * log(p))
}

shannon_by_run <- plot_df2 %>%
  group_by(antcon, rep, time, carbon) %>%
  summarise(shannon = shannon_index(abundance_cal), richness = sum(abundance_cal > 0), .groups = "drop") %>%
  mutate(time = factor(time, levels = times), antcon = factor(antcon, levels = group_levels))

shannon_summary <- shannon_by_run %>%
  group_by(antcon, time, carbon) %>%
  summarise(mean_shannon = mean(shannon, na.rm = TRUE), sd_shannon = sd(shannon, na.rm = TRUE), n = sum(!is.na(shannon)), .groups = "drop")

richness_summary <- shannon_by_run %>%
  group_by(antcon, time, carbon) %>%
  summarise(mean_richness = mean(richness, na.rm = TRUE), sd_richness = sd(richness, na.rm = TRUE), n = sum(!is.na(richness)), .groups = "drop")

carbons <- unique(shannon_by_run$carbon)

# ============================================================
# 5. Shannon diversity and richness bar plots
# ============================================================

plot_diversity <- function(df_run, df_summary, metric, mean_col, sd_col, y_label) {
  
  plots <- lapply(carbons, function(carb) {
    
    df_run_i <- df_run %>% filter(carbon == carb)
    df_sum_i <- df_summary %>% filter(carbon == carb)
    
    ggplot() +
      geom_jitter(data = df_run_i, aes(x = time, y = .data[[metric]], color = antcon, group = antcon), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), alpha = 0.5, size = 1) +
      geom_col(data = df_sum_i, aes(x = time, y = .data[[mean_col]], fill = antcon, group = antcon), position = position_dodge(width = 0.8), width = 0.7, color = "black", alpha = 0.7) +
      geom_errorbar(data = df_sum_i, aes(x = time, ymin = .data[[mean_col]] - .data[[sd_col]], ymax = .data[[mean_col]] + .data[[sd_col]], group = antcon), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
      scale_fill_manual(values = my_colors, name = "Antibiotic + Conc.") +
      scale_color_manual(values = my_colors, guide = "none") +
      labs(x = "Time (h)", y = y_label, title = paste0("carbon: ", carb)) +
      theme_diversity
  })
  
  wrap_plots(plots, ncol = min(2, length(plots)))
}

p_shannon <- plot_diversity(shannon_by_run, shannon_summary, "shannon", "mean_shannon", "sd_shannon", "Shannon index")

ggsave("Shannon_over_time_by_carbon.pdf", plot = p_shannon, width = 18 * min(2, length(carbons)), height = 6)

p_richness <- plot_diversity(shannon_by_run, richness_summary, "richness", "mean_richness", "sd_richness", "Richness")

ggsave("Richness_over_time_by_carbon.pdf", plot = p_richness, width = 18 * min(2, length(carbons)), height = 6)

# ============================================================
# 6. Calculate relative abundance within each replicate
# ============================================================

df_rel <- plot_df2 %>%
  group_by(carbon, antcon, rep, time) %>%
  mutate(abundance_rel = abundance_cal / sum(abundance_cal, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(name = factor(name, levels = strain_list), antcon = factor(antcon, levels = group_levels), time = factor(time, levels = times))

df_plot <- df_rel %>%
  group_by(carbon, name, antcon, time) %>%
  summarise(abundance_rel_mean = mean(abundance_rel, na.rm = TRUE), .groups = "drop")

# ============================================================
# 9. Community composition ribbon plot
# ============================================================

df_ribbon <- df_plot %>%
  group_by(carbon, antcon, time) %>%
  arrange(name, .by_group = TRUE) %>%
  mutate(ymin = cumsum(abundance_rel_mean) - abundance_rel_mean, ymax = cumsum(abundance_rel_mean)) %>%
  ungroup()

p_ribbon <- ggplot(df_ribbon, aes(x = as.numeric(time), ymin = ymin, ymax = ymax, fill = name)) +
  geom_ribbon(aes(group = name), alpha = 0.8, colour = NA) +
  geom_line(aes(y = ymax, group = name, colour = name), linewidth = 0.25, show.legend = FALSE) +
  facet_grid(carbon ~ antcon) +
  scale_x_continuous(breaks = seq_along(times), labels = times) +
  scale_fill_manual(values = color_58, limits = strain_list, guide = guide_legend(ncol = 5, byrow = TRUE)) +
  scale_colour_manual(values = color_58, guide = "none") +
  labs(x = "Time (h)", y = "Composition", fill = NULL) +
  theme_composition

ggsave("Over_time-stacked_bar_mean.pdf", plot = p_ribbon, width = 18, height = 6)

