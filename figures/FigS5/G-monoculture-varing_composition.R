
library(rstudioapi)
library(dplyr)
library(ggplot2)
library(patchwork)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# ==== 1. Load input data =====================================

combined_df <- read.delim("0804_8panels_M9CA-mean_4h-strain_indentity.txt", header = TRUE, sep = "\t", check.names = FALSE)
df_position <- read.csv("barcode_strain_allocation.csv", header = TRUE)

mixtem_list <- paste0(1:8, "_37")
color_57 <- c(
  "#db8d54", "#8f8e98", "#7f8f99", "#82c7db", "#d3847c", "#9fc49b",
           "#c3999d", "#d2c4df", "#3d4f6d", "#a3c8d4", "#c2d2aa", "#6f8288",
           "#dee3ea", "#9b8bb3", "#f2b671", "#2b3b4c", "#8d4025", "#e3d6e3",
           "#3d607e", "#d6a86c", "#cbd9e3", "#aac89c", "#2c2c2d", "#642119",
           "#7692b1", "#e0b36b", "#cae0e0", "#7b8894", "#9dcece", "#eab274",
           "#59697A", "#7692b0", "#d7aa6d", "#7aa7d5", "#96c9dd", "#c6b7d7",
           "#f6c89b", "#61883a", "#dc8f35", "#a0cbcf", "#e1b36a", "#89c4de",
           "#394254", "#d6a967", "#728245", "#4c1815", "#ca94aa", "#7db2d8",
           "#dd9948", "#d18980", "#7aadd7", "#67735f", "#631c17", "#f2c296",
           "#b4b6cc", "#b8c2a7", "#9aadd8"
)

strain_list <- sort(unique(df_position$name))

color_57 <- setNames(color_57, strain_list)


global_min <- min(c(combined_df$rate_mono, combined_df$rate_mix), na.rm = TRUE)
global_max <- max(c(combined_df$rate_mono, combined_df$rate_mix), na.rm = TRUE)

pad <- 0.05 * (global_max - global_min)
axis_limits <- c(global_min - pad, global_max + pad)

# ==== 6. Generate community-specific scatter plots ===========

plot_list <- vector("list", length(mixtem_list))

for (i in seq_along(mixtem_list)) {
  
  target_mix <- mixtem_list[[i]]
  
  data_plot <- combined_df %>% dplyr::filter(mixtem == target_mix)
  
  p <- ggplot(data_plot, aes(x = rate_mono, y = rate_mix, color = name)) +
    geom_point(size = 1, shape = 16) +
    geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.6) +
    scale_color_manual(values = color_57, guide = "none") +
    coord_fixed(xlim = axis_limits, ylim = axis_limits, ratio = 1) +
    labs(title = sub("_37", "", target_mix), x = "G in monoculture", y = "G in community") +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), axis.title = element_blank(), axis.text = element_text(size = 8, color = "black"), axis.ticks = element_line(color = "black", linewidth = 0.5), plot.title = element_text(hjust = 0.5, size = 10), plot.margin = margin(2, 2, 2, 2), legend.position = "none")
  
  plot_list[[i]] <- p
}

# ==== 7. Combine and export plots ============================

combined_plot <- patchwork::wrap_plots(plot_list, ncol = 4)

ggsave("0804_8panels_M9CA-mean_4h-strain_indentity.pdf", plot = combined_plot, width = 6, height = 4, units = "in", device = cairo_pdf)






