# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

antibiotics <- c("Non_treated_dilu0", "Carbenicillin100", "Carbenicillin130")
times <- c(4, 5, 6, 8, 10, 23, 24)

data <- read.delim("G_g_L_k30.txt", header = TRUE, comment.char = "#", check.names = FALSE)

data8_cleaned <- data %>%
  dplyr::filter(carbon == "LB", antcon %in% antibiotics)

plot_df2 <- data8_cleaned %>%
  dplyr::filter(time %in% times) %>%
  dplyr::mutate(antcon = factor(antcon, levels = antibiotics), time = factor(time, levels = times))

stopifnot(nrow(plot_df2) > 0)

# ============================================================
# 2. Define treatment colors and plot theme
# ============================================================

my_colors <- c(
  "Non_treated_dilu0" = "grey60",
  "Carbenicillin100" = "#4292C6",
  "Carbenicillin130" = "#084594"
)

theme_diversity <- theme_bw(base_size = 16) +
  theme(axis.text = element_text(color = "black", size = 20), axis.title = element_text(color = "black", size = 20), plot.title = element_text(hjust = 0.5, size = 20), legend.position = "right", panel.grid = element_blank())

# ============================================================
# 3. Define strain order and strain-specific colors
# ============================================================

strain_list <- unique(na.omit(as.character(data$name)))
strain_list <- strain_list[order(as.numeric(sub("^k", "", strain_list)))]

color_57 <- c(
  "#db8d54", "#8f8e98", "#7f8f99", "#82c7db", "#d3847c", "#9fc49b",
           "#c3999d", "#d2c4df", "#3d4f6d", "#a3c8d4", "#c2d2aa", "#6f8288",
           "#dee3ea", "#9b8bb3", "#f2b671", "#2b3b4c", "#8d4025", "#e3d6e3",
           "#3d607e", "#d6a86c", "#cbd9e3", "#aac89c", "#2c2c2d", "#642119",
           "#7692b1", "#e0b36b", "#cae0e0", "#7b8894", "#9dcece", "#eab274",
           "#394254", "#7692b0", "#d7aa6d", "#7aa7d5", "#96c9dd", "#c6b7d7",
           "#f6c89b", "#61883a", "#dc8f35", "#a0cbcf", "#e1b36a", "#89c4de",
           "#394254", "#d6a967", "#728245", "#4c1815", "#ca94aa", "#7db2d8",
           "#dd9948", "#d18980", "#7aadd7", "#67735f", "#631c17", "#f2c296",
           "#b4b6cc", "#b8c2a7", "#7aadd7"
)

stopifnot(length(strain_list) == length(color_57))

color_57 <- setNames(color_57, strain_list)

plot_df2 <- plot_df2 %>%
  dplyr::mutate(name = factor(name, levels = strain_list))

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
  dplyr::group_by(antcon, rep, time, carbon) %>%
  dplyr::summarise(shannon = shannon_index(abundance_cal), richness = sum(abundance_cal > 0), .groups = "drop")

shannon_summary <- shannon_by_run %>%
  dplyr::group_by(antcon, time, carbon) %>%
  dplyr::summarise(mean_shannon = mean(shannon, na.rm = TRUE), sd_shannon = sd(shannon, na.rm = TRUE), n = sum(!is.na(shannon)), .groups = "drop")

richness_summary <- shannon_by_run %>%
  dplyr::group_by(antcon, time, carbon) %>%
  dplyr::summarise(mean_richness = mean(richness, na.rm = TRUE), sd_richness = sd(richness, na.rm = TRUE), n = sum(!is.na(richness)), .groups = "drop")

# ============================================================
# 5. Shannon diversity bar plot
# ============================================================

p_shannon <- ggplot() +
  geom_col(data = shannon_summary, aes(x = time, y = mean_shannon, fill = antcon, group = antcon), position = position_dodge(width = 0.8), width = 0.7, color = "black", alpha = 0.7) +
  geom_errorbar(data = shannon_summary, aes(x = time, ymin = mean_shannon - sd_shannon, ymax = mean_shannon + sd_shannon, group = antcon), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
  geom_point(data = shannon_by_run, aes(x = time, y = shannon, color = antcon, group = antcon), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123), size = 1.5, shape = 16) +
  scale_fill_manual(values = my_colors, breaks = antibiotics, name = "Antibiotic + Conc.") +
  scale_color_manual(values = my_colors, guide = "none") +
  scale_x_discrete(limits = as.character(times)) +
  labs(x = "Time (h)", y = "Shannon index", title = "LB") +
  theme_diversity

ggsave("Shannon_over_time_by_carbon.pdf", plot = p_shannon, width = 18, height = 6)

# ============================================================
# 6. Richness bar plot
# ============================================================

p_richness <- ggplot() +
  geom_col(data = richness_summary, aes(x = time, y = mean_richness, fill = antcon, group = antcon), position = position_dodge(width = 0.8), width = 0.7, color = "black", alpha = 0.7) +
  geom_errorbar(data = richness_summary, aes(x = time, ymin = mean_richness - sd_richness, ymax = mean_richness + sd_richness, group = antcon), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
  geom_point(data = shannon_by_run, aes(x = time, y = richness, color = antcon, group = antcon), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123), size = 1.5, shape = 16) +
  scale_fill_manual(values = my_colors, breaks = antibiotics, name = "Antibiotic + Conc.") +
  scale_color_manual(values = my_colors, guide = "none") +
  scale_x_discrete(limits = as.character(times)) +
  labs(x = "Time (h)", y = "Richness", title = "LB") +
  theme_diversity

ggsave("Richness_over_time_by_carbon.pdf", plot = p_richness, width = 18, height = 6)

# ============================================================
# 7. Calculate replicate-level relative abundance
# ============================================================

df_rel <- plot_df2 %>%
  dplyr::group_by(carbon, antcon, rep, time) %>%
  dplyr::mutate(abundance_rel = abundance_cal / sum(abundance_cal, na.rm = TRUE)) %>%
  dplyr::ungroup()

# ============================================================
# 8. Calculate mean community composition across replicates
# ============================================================

df_plot <- df_rel %>%
  dplyr::group_by(carbon, name, antcon, time) %>%
  dplyr::summarise(abundance_rel_mean = mean(abundance_rel, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(name = factor(name, levels = strain_list), antcon = factor(antcon, levels = antibiotics), time = factor(time, levels = times)) %>%
  dplyr::arrange(carbon, antcon, time, name)

# ============================================================
# 9. Calculate cumulative abundance boundaries
# ============================================================

df_plot1 <- df_plot %>%
  dplyr::group_by(carbon, antcon, time) %>%
  dplyr::arrange(name, .by_group = TRUE) %>%
  dplyr::mutate(ymin = cumsum(abundance_rel_mean) - abundance_rel_mean, ymax = cumsum(abundance_rel_mean)) %>%
  dplyr::ungroup()

# ============================================================
# 10. Community composition over time
# ============================================================

p_composition <- ggplot(df_plot1, aes(x = as.numeric(time), ymin = ymin, ymax = ymax, fill = name)) +
  geom_ribbon(aes(group = name), alpha = 0.8, colour = NA) +
  geom_line(aes(y = ymax, group = name, colour = name), linewidth = 0.25, show.legend = FALSE) +
  facet_grid(carbon ~ antcon) +
  scale_x_continuous(breaks = seq_along(times), labels = times) +
  scale_fill_manual(values = color_57, limits = strain_list, breaks = strain_list, drop = FALSE, guide = guide_legend(ncol = 5, byrow = TRUE)) +
  scale_colour_manual(values = color_57, limits = strain_list, guide = "none") +
  labs(x = "Time (h)", y = "Composition", fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = "black", fill = "transparent"), axis.text = element_text(size = 15, colour = "black"), axis.title = element_text(size = 16, colour = "black"), legend.text = element_text(size = 11, colour = "black"), legend.position = "right")

ggsave("Over_time-stacked_bar_mean.pdf", plot = p_composition, width = 18, height = 5)





