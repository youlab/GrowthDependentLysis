
library(rstudioapi)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
# Specify the path 
file_path <- getwd()
# ============================================================
# Biomass fraction calibration for individual strains
# ============================================================

library(dplyr)
library(ggplot2)
library(cowplot)

# ==== 1. Load calibration data ===============================

data8_cleaned <- read.csv("calibration-abundance_factor.csv", header = TRUE)

strain_list_1 <- unique(na.omit(data8_cleaned$name))

# ==== 2. Initialize regression results and plot list =========

data8_plate_before_calibration <- data.frame()
plots <- vector("list", length(strain_list_1))

# ==== 3. Strain-specific regression and visualization =======

for (i in seq_along(strain_list_1)) {
  
  strain_name <- strain_list_1[[i]]
  
  data8_plate_i <- data8_cleaned %>% filter(name == strain_name, is.finite(log_od_abundance), is.finite(log_expected_abundance))
  
  # Linear regression with zero intercept
  
  fit <- lm(log_expected_abundance ~ log_od_abundance - 1, data = data8_plate_i)
  fit_summary <- summary(fit)
  
  p.value <- fit_summary$coefficients[1, 4]
  adjR2 <- round(fit_summary$adj.r.squared, 3)
  calibration_factor <- round(unique(data8_plate_i$abundance_factor), 3)
  
  # Store regression statistics
  
  data8_plate_before_calibration <- bind_rows(data8_plate_before_calibration, data.frame(strain = strain_name, calibration_factor = calibration_factor, R2 = adjR2, p.value = p.value))
  
  # Generate strain-specific calibration plot
  
  R2_lab <- sprintf("italic(R^2) == %.3f", adjR2)
  
  p <- ggplot(data8_plate_i, aes(x = log_od_abundance, y = log_expected_abundance)) +
    geom_point(size = 1.5, shape = 16) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    annotate("text", x = -3.9, y = -0.5, label = R2_lab, parse = TRUE, hjust = 0, color = "black", size = 5) +
    xlim(-4, 0) +
    ylim(-4, 0) +
    labs(x = "Measured biomass fraction (lg)", y = "Calibrated biomass fraction (lg)", title = strain_name) +
    theme(plot.background = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
          axis.line = element_blank(),
          axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 20))
  
  plots[[i]] <- p
}

# ==== 4. Export regression statistics ========================
#write.csv(data8_plate_before_calibration, "fraction_factor-calibration-abundance.csv", row.names = FALSE)

# ==== 5. Combine and export calibration plots ================

p_combined <- plot_grid(plotlist = plots, ncol = 10)

ggsave("calibration-abundance-combined_plots.pdf", plot = p_combined, width = 16, height = 10, units = "in")
