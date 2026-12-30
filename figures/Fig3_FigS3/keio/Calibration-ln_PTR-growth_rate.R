library(rstudioapi)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# ============================================================
# Strain-specific calibration of PTR and effective growth rate
# ============================================================
library(ggplot2)
library(cowplot)

# ==== 1. Load calibration data ===============================

data8_plate_plot <- read.csv("Calibration-lnPTR-growth_rate-plot_57strains.csv", header = TRUE)

strain_list <- unique(data8_plate_plot$strain)

# ==== 2. Initialize regression results and plot list =========

data8_plate_calibration <- data.frame()
plots <- vector("list", length(strain_list))

# ==== 3. Strain-specific linear regression and visualization ==

for (i in seq_along(strain_list)) {
  
  strain_name <- strain_list[[i]]
  
  data8_plate_i <- data8_plate_plot[data8_plate_plot$strain == strain_name, ]
  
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
  p.value <- round(fit_summary$coefficients[2, 4], 12)
  adjR2 <- round(fit_summary$adj.r.squared, 3)
  
  # Store regression results
  
  data8_plate_calibration <- rbind(data8_plate_calibration, data.frame(strain = strain_name, slope = slope, intercept = intercept, R2 = adjR2, p.value = p.value, intercept_se = intercept_se, slope_se = slope_se, Covab = Covab, rse = rse))
  
  # Generate strain-specific calibration plot
  
  p <- ggplot(data8_plate_i, aes(x = ln_ptr, y = growth_rate)) +
    geom_point(size = 1) +
    geom_smooth(method = "lm", color = "#33498C", formula = y ~ x, se = TRUE, level = 0.95) +
    annotate("text", x = 0.05, y = 1.0, label = strain_name, hjust = 0, color = "black", size = 7) +
    xlim(-1, 2) +
    ylim(0, 1.2) +
    labs(x = "ln(PTR)", y = "Effective growth rate (G)") +
    theme(plot.background = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
          axis.line = element_blank(),
          axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          legend.position = "none")
  
  plots[[i]] <- p
}

# ==== 4. Export regression parameters ========================

write.csv(data8_plate_calibration, "Calibration-ln_PTR-growth_rate-formulas.csv", row.names = FALSE)

# ==== 5. Combine and export calibration plots ================

p_combined <- plot_grid(plotlist = plots, ncol = 8)

ggsave("Calibration-ln_PTR-growth_rate-combined_plots.pdf", plot = p_combined, width = 8, height = 8.1, units = "in")



### plot the distribution of slope and intercept
data8_plate_calibration<- read.csv("./Calibration-ln_PTR-growth_rate-formulas.csv",header=TRUE)
library(ggplot2)
par(mar=c(5,5,2,2))
p2 <- ggplot(data8_plate_calibration, aes(x=as.numeric(slope),y=as.numeric(intercept))) +
  geom_point(size=2) +
  theme(plot.background=element_blank(),
        panel.grid=element_blank(),panel.background=element_blank(),panel.border=element_rect(color="black",linewidth=0.8,fill=NA),
        axis.line=element_blank(),axis.ticks=element_line(color="black",linewidth=0.8),
        axis.text=element_text(color="black",size=20),
        axis.title=element_text(color="black",size=20),
        legend.background=element_blank(),legend.key=element_blank(),legend.text=element_text(color="black",size=20),legend.title=element_text(color="black",size=20))+
  theme(plot.title = element_text(hjust = 0.5, size=20))+  
  labs(x = 'Slope', y = 'Intercept')
ggsave("Plot_scatter-ln_PTR-growth_rate-slope_intercept_distribution.pdf",  width = 6, height = 5)  
dev.off()