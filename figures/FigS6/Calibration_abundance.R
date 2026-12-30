# ============================================================
# Biomass fraction calibration and robustness analysis
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)
library(cowplot)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# ==== 1. Load and filter calibration data ====================

data_1 <- read.csv("calibration_abundance.csv", header = TRUE)
data8_cleaned_1 <- data_1 %>% dplyr::filter(mix != "mix1")
strain_list_1 <- unique(na.omit(data8_cleaned_1$name))

# ==== 2. Initialize regression results and plot list =========

data8_plate_before_calibration <- data.frame()
plots <- vector("list", length(strain_list_1))

# ==== 3. Define plot theme ===================================

theme_calibration <- theme(plot.background = element_blank(), panel.grid = element_blank(), panel.background = element_blank(), panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA), axis.line = element_blank(), axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, size = 14))

# ==== 4. Strain-specific regression and visualization ========

for (i in seq_along(strain_list_1)) {
  
  strain_name <- strain_list_1[[i]]
  
  data8_plate_i <- data8_cleaned_1 %>% dplyr::filter(name == strain_name)
  
  # Linear regression with zero intercept
  
  fit <- lm(log_expected_abundance ~ log_od_abundance - 1, data = data8_plate_i)
  fit_summary <- summary(fit)
  
  p.value <- fit_summary$coefficients[1, 4]
  adjR2 <- fit_summary$adj.r.squared
  calibration_factor <- unique(data8_plate_i$abundance_factor)
  
  # Store regression statistics
  
  data8_plate_before_calibration <- dplyr::bind_rows(data8_plate_before_calibration, data.frame(strain = strain_name, calibration_factor = calibration_factor, R2 = adjR2, p.value = p.value))
  
  # Generate strain-specific calibration plot
  
  R2_lab <- sprintf("italic(R^2) == %.3f", adjR2)
  
  p <- ggplot(data8_plate_i, aes(x = log_od_abundance, y = log_expected_abundance)) +
    geom_point(size = 1.5, shape = 16) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    annotate("text", x = -2.9, y = -0.3, label = R2_lab, parse = TRUE, hjust = 0, color = "black", size = 5) +
    xlim(-3, 0) +
    ylim(-3, 0) +
    labs(x = "Measured biomass fraction (lg)", y = "Calibrated biomass fraction (lg)", title = strain_name) +
    theme_calibration
  
  plots[[i]] <- p
}

# ==== 5. Combine and export calibration plots ================

p_combined <- cowplot::plot_grid(plotlist = plots, ncol = 6)

ggsave("calibration-abundance-combined_plots.pdf", plot = p_combined, width = 11, height = 4, units = "in")

# ==== 6. Export regression statistics ========================
#write.csv(data8_plate_before_calibration, "calibration-abundance_fitting.csv", row.names = FALSE)

#abundance_calibration_robustness <- data8_cleaned %>% dplyr::select(name, log_expected_abundance, log_od_abundance)
#write.csv(abundance_calibration_robustness, "abundance_calibration_robustness.csv", row.names = FALSE)


