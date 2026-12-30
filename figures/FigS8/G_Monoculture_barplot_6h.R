# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)
library(cowplot)
library(scales)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
strain_mono_rate <- read.delim("G_Monoculture_6h.txt", header = TRUE, sep = "\t", comment.char = "", quote = "", check.names = FALSE)
# ============================================================
# 15. Monoculture effective growth rate bar plot
# ============================================================
gradient_colors <- c("#2b83ba", "#fff3b0", "#d7191c")

strain_mono_rate$color <- scales::col_numeric(palette = gradient_colors, domain = range(strain_mono_rate$mean_rate_cal))(strain_mono_rate$mean_rate_cal)

color_palette <- setNames(strain_mono_rate$color, strain_mono_rate$name)

mono_panel_data <- strain_mono_rate %>%
  dplyr::arrange(mean_rate_cal) %>%
  dplyr::mutate(sem = sd_rate_cal / sqrt(n), name = factor(name, levels = name))

p_mono <- ggplot(mono_panel_data, aes(x = name, y = mean_rate_cal, fill = mean_rate_cal)) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = mean_rate_cal - sem, ymax = mean_rate_cal + sem, color = mean_rate_cal), width = 0.3, linewidth = 0.6) +
  scale_fill_gradientn(colors = gradient_colors, name = "Monoculture\nG (6 h)") +
  scale_color_gradientn(colors = gradient_colors, guide = "none") +
  labs(x = "Strain", y = expression("Effective growth rate (" * h^{-1} * ")")) +
  coord_cartesian(ylim = c(0, 0.8)) +
  theme_bw() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 10), legend.position = "right")

ggsave("G_Monoculture_barplot_6h.pdf", plot = p_mono, width = 10, height = 4)

