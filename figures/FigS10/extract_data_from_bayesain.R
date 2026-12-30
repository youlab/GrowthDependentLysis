# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)
library(cowplot)
library(scales)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

rep_i <- 2

input_model1_1 <- read.csv("first_data-lnPTR-growth_rate-plot_57strains.csv", header = TRUE)
input_model1_2 <- read.delim("curves.txt", header = TRUE, sep = "\t", row.names = NULL)
df_strain <- read.csv("barcode_strain_allocation.csv", header = TRUE)

input_model2_raw <- read.delim("od_3rep_250511_M9CA_sensitive_Carbenicillin70_37_1.txt", header = TRUE, sep = "\t", row.names = NULL)
input_model2_1 <- read.delim("fit_curves.txt", header = TRUE, sep = "\t", row.names = NULL)

input_model4_3 <- read.delim("scatter_time_series.txt", header = TRUE, sep = "\t", row.names = NULL)
input_model4_1 <- read.delim("scatter.txt", header = TRUE, sep = "\t", row.names = NULL)
input_model4_2 <- read.delim("regression_curves.txt", header = TRUE, sep = "\t", row.names = NULL)

data_mono <- read.delim("G_g_L-mono_250804.txt", header = TRUE, sep = "\t", row.names = NULL)

strain_list <- unique(na.omit(df_strain$name))

# ============================================================
# 2. Standardize column names and select replicate 2
# ============================================================

names(input_model2_1)[names(input_model2_1) == "species"] <- "name"
names(input_model4_3)[names(input_model4_3) == "species"] <- "name"
names(input_model4_1)[names(input_model4_1) == "species"] <- "name"

input_model2_raw <- input_model2_raw %>% dplyr::filter(rep == rep_i)
input_model2_1 <- input_model2_1 %>% dplyr::filter(rep == rep_i)

input_model4_3 <- input_model4_3 %>% dplyr::filter(rep == rep_i)
input_model4_1 <- input_model4_1 %>% dplyr::filter(rep == rep_i)
input_model4_2 <- input_model4_2 %>% dplyr::filter(rep == rep_i)

if ("rep" %in% names(input_model1_1)) input_model1_1 <- input_model1_1 %>% dplyr::filter(rep == rep_i)
if ("rep" %in% names(input_model1_2)) input_model1_2 <- input_model1_2 %>% dplyr::filter(rep == rep_i)

data_mono <- data_mono %>% dplyr::filter(rep == rep_i)

stopifnot(nrow(input_model2_raw) > 0, nrow(input_model2_1) > 0, nrow(input_model4_3) > 0, nrow(input_model4_1) > 0, nrow(input_model4_2) > 0)

# ============================================================
# 3. Define common plot themes
# ============================================================

theme_common <- theme(plot.background = element_blank(), panel.grid = element_blank(), panel.background = element_blank(), panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA), axis.line = element_blank(), axis.ticks = element_line(color = "black", linewidth = 0.8), axis.text = element_text(color = "black", size = 18), axis.title = element_text(color = "black", size = 18), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 16))

theme_no_axis <- theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank())

# ============================================================
# 4. Bayesian calibration of PTR and effective growth rate
# ============================================================

plots <- list()

for (strain_i in strain_list) {
  
  data8_plate_i <- input_model1_1 %>% dplyr::filter(strain == strain_i)
  data8_fit_i <- input_model1_2 %>% dplyr::filter(strain == strain_i)
  
  if (nrow(data8_plate_i) == 0 || nrow(data8_fit_i) == 0) next
  
  p <- ggplot() +
    geom_point(data = data8_plate_i, aes(x = as.numeric(ln_ptr), y = as.numeric(growth_rate)), size = 1) +
    geom_ribbon(data = data8_fit_i, aes(x = x, ymin = mu_lo, ymax = mu_hi), fill = "#6C7FBF", alpha = 0.2) +
    geom_line(data = data8_fit_i, aes(x = x, y = y_mean), color = "#33498C", linewidth = 1) +
    annotate("text", x = 0.05, y = 1.0, label = strain_i, hjust = 0, color = "black", size = 7) +
    xlim(-1, 2) +
    ylim(0, 1.2) +
    labs(x = "ln(PTR)", y = "Effective growth rate (G)") +
    theme_common +
    theme_no_axis
  
  plots[[strain_i]] <- p
}

p_calibration <- cowplot::plot_grid(plotlist = plots, ncol = 8)
#ggsave("Calibration-ln_PTR-growth_rate-combined_plots_bayesian.pdf", plot = p_calibration, width = 8, height = 8.1)

# ============================================================
# 5. Bayesian fitting of individual population biomass
# ============================================================

ln_od_ind_min <- min(input_model2_raw$ln_od_ind, na.rm = TRUE)
ln_od_ind_max <- max(input_model2_raw$ln_od_ind, na.rm = TRUE)
time_max <- max(input_model2_raw$time, na.rm = TRUE)

plots <- list()
plots_axis <- list()

for (strain_i in strain_list) {
  
  data8_plate_k <- input_model2_raw %>% dplyr::filter(name == strain_i)
  data8_fit_k <- input_model2_1 %>% dplyr::filter(name == strain_i)
  
  if (nrow(data8_plate_k) == 0 || nrow(data8_fit_k) == 0) next
  
  p <- ggplot() +
    geom_point(data = data8_plate_k, aes(x = as.numeric(time), y = as.numeric(ln_od_ind)), size = 1) +
    geom_ribbon(data = data8_fit_k, aes(x = t, ymin = y_lo, ymax = y_hi), fill = "#6C7FBF", alpha = 0.2) +
    geom_line(data = data8_fit_k, aes(x = t, y = y_mean), color = "#33498C", linewidth = 1) +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    xlim(3.5, time_max) +
    ylim(ln_od_ind_min, ln_od_ind_max) +
    labs(x = "Time (h)", y = "ln(OD600)", title = strain_i) +
    theme_common
  
  plots_axis[[strain_i]] <- p
  plots[[strain_i]] <- p + theme_no_axis
}

# Export the last available strain plot with axes

if (length(plots_axis) > 0) {
  
  strain_last <- tail(names(plots_axis), 1)
  
  ggsave(paste0("Individual_population-od_time-in_", strain_last, "-rep2-axis.pdf"), plot = plots_axis[[strain_last]], width = 3, height = 3)
}

# Combine individual population biomass plots

p_biomass <- cowplot::plot_grid(plotlist = plots, ncol = 10)

ggsave("Individual_population-od_time-rep2.pdf", plot = p_biomass, width = 16, height = 10)

# ============================================================
# 6. Individual population effective growth rate dynamics
# ============================================================

G_min <- min(input_model4_3$G_lo, na.rm = TRUE)
G_max <- max(input_model4_3$G_hi, na.rm = TRUE)
time_max <- max(input_model4_3$time, na.rm = TRUE)

plots <- list()
plots_axis <- list()

for (strain_i in strain_list) {
  
  data8_plate_k <- input_model4_3 %>% dplyr::filter(name == strain_i)
  
  if (nrow(data8_plate_k) == 0) next
  
  p <- ggplot(data8_plate_k, aes(x = as.numeric(time), y = as.numeric(G_mean))) +
    geom_point(size = 1) +
    geom_line(linewidth = 0.5) +
    geom_errorbar(aes(ymin = G_lo, ymax = G_hi), width = 0.3, alpha = 0.8, linewidth = 0.4) +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    xlim(3.5, time_max) +
    ylim(G_min, G_max) +
    labs(x = "Time (h)", y = "Effective growth rate (G)", title = strain_i) +
    theme_common
  
  plots_axis[[strain_i]] <- p
  plots[[strain_i]] <- p + theme_no_axis
}

# Export the last available strain plot with axes

if (length(plots_axis) > 0) {
  
  strain_last <- tail(names(plots_axis), 1)
  
  ggsave(paste0("Individual_population-G_time-in_", strain_last, "-rep2-axis.pdf"), plot = plots_axis[[strain_last]], width = 3, height = 3)
}

# Combine individual effective growth rate plots

p_G <- cowplot::plot_grid(plotlist = plots, ncol = 10)

ggsave("Individual_population-G_time-rep2.pdf", plot = p_G, width = 16, height = 10)

# ============================================================
# 7. Individual population lysis rate dynamics
# ============================================================

data_L <- input_model4_3 %>% dplyr::filter(time != 4)

L_min <- min(data_L$L_lo, na.rm = TRUE)
L_max <- max(data_L$L_hi, na.rm = TRUE)
time_max <- max(data_L$time, na.rm = TRUE)

plots <- list()
plots_axis <- list()

for (strain_i in strain_list) {
  
  data8_plate_k <- data_L %>% dplyr::filter(name == strain_i)
  
  if (nrow(data8_plate_k) == 0) next
  
  p <- ggplot(data8_plate_k, aes(x = as.numeric(time), y = as.numeric(L_mean))) +
    geom_point(size = 1) +
    geom_line(linewidth = 0.5) +
    geom_errorbar(aes(ymin = L_lo, ymax = L_hi), width = 0.3, alpha = 0.8, linewidth = 0.4) +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    xlim(3.5, time_max) +
    ylim(L_min, L_max) +
    labs(x = "Time (h)", y = "Lysis rate (L)", title = strain_i) +
    theme_common
  
  plots_axis[[strain_i]] <- p
  plots[[strain_i]] <- p + theme_no_axis
}

# Export the k95 plot with axes

if ("k95" %in% names(plots_axis)) {
  ggsave("Individual_population-L_time-in_k95-rep2-axis.pdf", plot = plots_axis[["k95"]], width = 3, height = 3)
}

# Combine and export individual lysis rate plots

p_L <- cowplot::plot_grid(plotlist = plots, ncol = 10)

ggsave("Individual_population-L_time-rep2.pdf", plot = p_L, width = 16, height = 10)

# ============================================================
# 8. Assign strain colors based on monoculture growth rates
# ============================================================

strain_mono_rate <- data_mono %>%
  dplyr::filter(time == 6, is.finite(rate_cal)) %>%
  dplyr::group_by(name) %>%
  dplyr::summarise(mean_rate_cal = mean(rate_cal), .groups = "drop") %>%
  dplyr::arrange(mean_rate_cal)

gradient_colors <- c("#2b83ba", "#fff3b0", "#d7191c")

strain_mono_rate$color <- scales::col_numeric(palette = gradient_colors, domain = range(strain_mono_rate$mean_rate_cal))(strain_mono_rate$mean_rate_cal)

color_palette <- setNames(strain_mono_rate$color, strain_mono_rate$name)

# ============================================================
# 9. Bayesian relationship between growth and lysis rates
# ============================================================

data8_plate_r <- input_model4_1
data8_fit_r <- input_model4_2

x_range <- c(0, 0.6)
y_range <- c(0, 1.2)

p_GL <- ggplot(data8_plate_r, aes(x = G_mean, y = L_mean, color = name)) +
  geom_ribbon(data = data8_fit_r, aes(x = x, ymin = line_lo, ymax = line_hi), inherit.aes = FALSE, fill = "grey", alpha = 0.2) +
  geom_line(data = data8_fit_r, aes(x = x, y = line_mean), inherit.aes = FALSE, color = "black", linewidth = 1) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = L_lo, ymax = L_hi), width = 0, alpha = 0.6, linewidth = 0.4) +
  geom_segment(aes(x = G_lo, xend = G_hi, y = L_mean, yend = L_mean), alpha = 0.6, linewidth = 0.4) +
  scale_color_manual(values = color_palette) +
  coord_cartesian(xlim = x_range, ylim = y_range) +
  labs(x = "Effective growth rate (G)", y = "Lysis rate (L)", title = "Rep 2") +
  theme_common +
  theme(plot.title = element_text(hjust = 0.5, size = 18))

ggsave("relationship-G_L-rep2.pdf", plot = p_GL, width = 3, height = 3)


