
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
# ============================================================
# Strain-specific PTR-growth rate calibration for 11 isolates
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)
library(cowplot)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# ==== 1. Load calibration data ===============================

raw_data_growth_rate <- read.csv("raw_data-lnPTR-growth_rate-plot_11isolates.csv", header = TRUE)
barcode_strain <- read.csv("barcode_strain_allocation.csv", header = TRUE)

strain_list <- unique(barcode_strain$name)

raw_data_growth_rate$name <- factor(raw_data_growth_rate$name, levels = strain_list)

# ==== 2. Initialize regression results and plot list ==========

data8_plate_calibration <- data.frame()
plots <- vector("list", length(strain_list))

# ==== 3. Strain-specific linear regression and visualization ==

for (i in seq_along(strain_list)) {
  
  strain_name <- strain_list[[i]]
  
  data8_plate_i <- raw_data_growth_rate %>% filter(name == strain_name)
  
  # Linear regression: growth rate ~ ln(PTR)
  
  fit <- lm(growth_rate ~ ln_ptr, data = data8_plate_i)
  fit_summary <- summary(fit)
  
  # Extract regression parameters and statistics
  
  intercept <- round(fit_summary$coefficients[1, 1], 3)
  slope <- round(fit_summary$coefficients[2, 1], 3)
  intercept_se <- round(fit_summary$coefficients[1, 2], 3)
  slope_se <- round(fit_summary$coefficients[2, 2], 3)
  rse <- round(fit_summary$sigma, 3)
  Covab <- round(vcov(fit)[1, 2], 3)
  p.value <- round(fit_summary$coefficients[2, 4], 20)
  adjR2 <- round(fit_summary$adj.r.squared, 3)
  
  # Store regression results
  
  data8_plate_calibration <- rbind(data8_plate_calibration, data.frame(strain = strain_name, slope = slope, intercept = intercept, R2 = adjR2, p.value = p.value, intercept_se = intercept_se, slope_se = slope_se, Covab = Covab, rse = rse))
  
  # Generate strain-specific calibration plot
  
  p <- ggplot(data8_plate_i, aes(x = ln_ptr, y = growth_rate)) +
    geom_point(size = 0.6) +
    geom_smooth(method = "lm", color = "#33498C", formula = y ~ x, se = TRUE, level = 0.95) +
    xlim(-1.8, 2.4) +
    ylim(0, 1.2) +
    labs(x = "ln(PTR)", y = "Effective growth rate (G)", title = strain_name) +
    theme(plot.background = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
          axis.line = element_blank(),
          axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 8, margin = margin(b = 1)))
  
  plots[[i]] <- p
}

# ==== 4. Export regression parameters ========================

write.csv(data8_plate_calibration, "Calibration-ln_PTR-growth_rate-formulas.csv", row.names = FALSE)

# ==== 5. Combine and export calibration plots ================

p_combined <- plot_grid(plotlist = plots, ncol = 2)

ggsave("Calibration-ln_PTR-growth_rate-combined_plots.pdf", plot = p_combined, width = 2, height = 7, units = "in")
