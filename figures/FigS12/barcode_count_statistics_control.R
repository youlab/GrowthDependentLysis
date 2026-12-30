# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)
library(cowplot)
library(scales)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

data <- read.delim("G_g_L_control.txt", header = TRUE, comment.char = "#", check.names = FALSE)
data_mono <- read.delim("G_g_L-mono_250804.txt", header = TRUE, sep = "\t", row.names = NULL)
df_position <- read.csv("barcode_strain_allocation.csv", header = TRUE)

control_name <- "Non_treated_dilu0"

data8_cleaned <- data %>% dplyr::filter(antcon == control_name)

stopifnot(nrow(data8_cleaned) > 0)

strain_list <- unique(na.omit(df_position$name))
carbon_list <- unique(na.omit(data8_cleaned$carbon))
time_list <- c(4, 5, 6, 8, 10)
r <- 1

# ============================================================
# 2. Assign strain colors based on monoculture growth rates
# ============================================================

strain_mono_rate <- data_mono %>%
  dplyr::filter(time == 6, is.finite(rate_cal), !is.na(name)) %>%
  dplyr::group_by(name) %>%
  dplyr::summarise(mean_rate_cal = mean(rate_cal, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(mean_rate_cal)

strain_mono_rate$color <- scales::col_numeric(palette = c("#2b83ba", "#fff3b0", "#d7191c"), domain = range(strain_mono_rate$mean_rate_cal, na.rm = TRUE))(strain_mono_rate$mean_rate_cal)

color_palette <- setNames(strain_mono_rate$color, strain_mono_rate$name)

missing_colors <- setdiff(unique(data8_cleaned$name), names(color_palette))

if (length(missing_colors) > 0) warning(paste("Missing monoculture colors:", paste(missing_colors, collapse = ", ")))

# ============================================================
# 3. Common plot themes
# ============================================================

theme_common <- theme(plot.background = element_blank(), panel.grid = element_blank(), panel.background = element_blank(), panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA), axis.line = element_blank(), axis.ticks = element_line(color = "black", linewidth = 0.8), axis.text = element_text(color = "black", size = 18), axis.title = element_text(color = "black", size = 18), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 16))

theme_no_axis <- theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank())

theme_GL <- theme_common +
  theme(axis.text = element_text(color = "black", size = 14), axis.title = element_text(color = "black", size = 14), plot.title = element_text(hjust = 0.5, size = 20))

# ============================================================
# 4. Community biomass dynamics across all replicates
# ============================================================

data_od <- data8_cleaned %>%
  dplyr::filter(name == "k1", time %in% time_list, is.finite(od_well))

od_well_max <- max(data_od$od_well, na.rm = TRUE)

data_od_summary <- data_od %>%
  dplyr::group_by(carbon, time) %>%
  dplyr::summarise(mean_od_well = mean(od_well, na.rm = TRUE), sd_od_well = sd(od_well, na.rm = TRUE), .groups = "drop")

plots <- list()

for (carbon_i in carbon_list) {
  
  data_plot <- data_od_summary %>% dplyr::filter(carbon == carbon_i)
  
  if (nrow(data_plot) == 0) next
  
  p <- ggplot(data_plot, aes(x = time, y = mean_od_well)) +
    geom_point(size = 2) +
    geom_line(linewidth = 0.8) +
    geom_errorbar(aes(ymin = mean_od_well - sd_od_well, ymax = mean_od_well + sd_od_well), width = 0.6, alpha = 0.7, linewidth = 0.6) +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    coord_cartesian(ylim = c(0, 1.2 * od_well_max)) +
    labs(x = "Time (h)", y = "OD600", title = carbon_i) +
    theme_common +
    theme(plot.title = element_text(hjust = 0.5, size = 18))
  
  plots[[carbon_i]] <- p
}

p_community_od <- cowplot::plot_grid(plotlist = plots, ncol = length(carbon_list))

ggsave("Community_OD_time-control-curves.pdf", plot = p_community_od, width = 8, height = 4)

# ============================================================
# 5. Individual population biomass dynamics for replicate 1
# ============================================================

data_biomass <- data8_cleaned %>%
  dplyr::filter(rep == r, time %in% time_list, is.finite(time), is.finite(ln_od_cal), name %in% strain_list)

for (carbon_i in carbon_list) {
  
  data_carbon <- data_biomass %>% dplyr::filter(carbon == carbon_i)
  
  if (nrow(data_carbon) == 0) next
  
  ln_od_cal_min <- min(data_carbon$ln_od_cal, na.rm = TRUE)
  ln_od_cal_max <- max(data_carbon$ln_od_cal, na.rm = TRUE)
  time_max <- max(data_carbon$time, na.rm = TRUE)
  
  plots <- list()
  
  for (strain_i in strain_list) {
    
    data_strain <- data_carbon %>% dplyr::filter(name == strain_i)
    
    if (nrow(data_strain) == 0) next
    
    p <- ggplot(data_strain, aes(x = time, y = ln_od_cal)) +
      geom_point(size = 1.5) +
      geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
      coord_cartesian(xlim = c(3.5, time_max), ylim = c(ln_od_cal_min, ln_od_cal_max)) +
      labs(x = "Time (h)", y = "ln(OD600)", title = strain_i) +
      theme_common +
      theme_no_axis
    
    if (dplyr::n_distinct(data_strain$time) >= 4) {
      p <- p + geom_smooth(method = "lm", formula = y ~ poly(x, 3, raw = TRUE), se = FALSE, color = "#33498C", linewidth = 0.8)
    }
    
    plots[[strain_i]] <- p
  }
  
  if (length(plots) == 0) next
  
  p_combined <- cowplot::plot_grid(plotlist = plots, ncol = 10)
  
  figurename <- paste0("Individual_population-od_time-in_", carbon_i, "-", control_name, "-with_k30-rep", r, ".pdf")
  
  ggsave(figurename, plot = p_combined, width = 16, height = 10)
}

# ============================================================
# 6. Prepare effective growth and lysis rate data
# ============================================================

data_GL <- data8_cleaned %>%
  dplyr::filter(rep == r, (carbon == "LB" & time == 5) | (carbon == "M9CA" & time == 6), is.finite(rate_cal), is.finite(lysis_rate))

x_range <- c(0, 1.5)
y_range <- c(0, 1.5)

# ============================================================
# 7. G-L scatter plots for replicate 1
# ============================================================

for (carbon_i in carbon_list) {
  
  data_plot <- data_GL %>% dplyr::filter(carbon == carbon_i)
  
  if (nrow(data_plot) == 0) next
  
  time_i <- unique(data_plot$time)
  
  p_GL <- ggplot(data_plot, aes(x = rate_cal, y = lysis_rate, color = name)) +
    geom_point(size = 1.5, shape = 16) +
    scale_color_manual(values = color_palette, na.value = "grey70") +
    coord_cartesian(xlim = x_range, ylim = y_range) +
    labs(x = "Effective growth rate (G)", y = "Lysis rate (L)") +
    theme_GL
  
  figurename <- paste0("relationship-G_L-in_", carbon_i,  "_rep", r, ".pdf")
  
  ggsave(figurename, plot = p_GL, width = 4, height = 4)
}





