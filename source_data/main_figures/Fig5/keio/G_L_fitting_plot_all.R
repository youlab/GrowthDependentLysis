# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(ggplot2)
library(scales)
library(broom)
library(cowplot)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

plot_df1 <- read.delim("G_r_L_od_abundance.txt", header = TRUE, sep = "\t", row.names = NULL)
data_mono <- read.delim("G_g_L-mono_250804.txt", header = TRUE, sep = "\t", row.names = NULL)

# ============================================================
# 2. Assign strain colors based on monoculture growth rates
# ============================================================

strain_mono_rate <- data_mono %>%
  filter(time == 6) %>%
  group_by(name) %>%
  summarise(mean_rate_cal = mean(rate_cal), .groups = "drop") %>%
  arrange(mean_rate_cal)

strain_mono_rate$color <- col_numeric(palette = c("#2b83ba", "#fff3b0", "#d7191c"), domain = range(strain_mono_rate$mean_rate_cal, na.rm = TRUE))(strain_mono_rate$mean_rate_cal)
color_palette <- setNames(strain_mono_rate$color, strain_mono_rate$name)

# ============================================================
# 3. Define experimental conditions and plot theme
# ============================================================
plot_df2 <- plot_df1 %>% filter(antcon != "Non_treated_dilu0", (carbon == "LB" & time == 5) | (carbon == "M9CA" & time == 6))
cond_list <- unique(plot_df2$cond_label)
reps_here <- c(1, 2, 3)

data9_formula <- data.frame()

theme_GL <- theme(
  plot.background = element_blank(),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
  axis.line = element_blank(),
  axis.ticks = element_line(color = "black", linewidth = 0.8),
  axis.text = element_text(color = "black", size = 14),
  axis.title = element_text(color = "black", size = 14),
  legend.position = "none",
  plot.title = element_text(hjust = 0.5, size = 14)
)

fmt <- function(x) formatC(x, format = "f", digits = 3)

# ============================================================
# 4. G-L relationships across experimental conditions
# ============================================================

for (cond in cond_list) {
  
  data_cond <- plot_df2 %>% filter(cond_label == cond, is.finite(rate_cal), is.finite(lysis_rate))
  
  if (nrow(data_cond) == 0) next
  
  ant <- unique(data_cond$ant)
  antcon <- unique(data_cond$antcon)
  carbon <- unique(data_cond$carbon)
  mix <- unique(data_cond$mix)
  tem <- unique(data_cond$tem)
  
  # Define condition-specific axis limits
  
  if (ant == "Amoxicillin" && carbon == "M9CA") {
    x_range <- c(0, 1.0)
    y_range <- c(0, 1.5)
  } else if (ant == "Amoxicillin" && carbon == "LB") {
    x_range <- c(0, 1.5)
    y_range <- c(0, 2.2)
  } else if (tem == 30 && carbon == "M9CA") {
    x_range <- c(0, 0.8)
    y_range <- c(0, 1.2)
  } else if (tem == 30 && carbon == "LB") {
    x_range <- c(0, 1.5)
    y_range <- c(0, 2.2)
  } else if (mix != "1") {
    x_range <- c(0, 1.5)
    y_range <- c(0, 2.0)
  } else if (antcon %in% c("Carbenicillin50", "Carbenicillin70", "Carbenicillin90") && mix == "1" && carbon == "M9CA") {
    x_range <- c(0, 0.7)
    y_range <- c(0, 1.2)
  } else if (ant == "Carbenicillin" && carbon == "LB") {
    x_range <- c(0, 1.0)
    y_range <- c(0, 1.8)
  } else if (ant == "Cefotaxime" && carbon == "M9CA") {
    x_range <- c(0, 0.8)
    y_range <- c(0, 1.4)
  } else if (ant == "Cefotaxime" && carbon == "LB") {
    x_range <- c(0, 1.3)
    y_range <- c(0, 2.0)
  } else if (ant %in% c("Non_treated_dilu", "Non_treated")) {
    x_range <- c(0, 1.5)
    y_range <- c(0, 1.5)
  } else {
    x_range <- range(c(0, max(data_cond$rate_cal)), na.rm = TRUE)
    y_range <- range(c(0, max(data_cond$lysis_rate)), na.rm = TRUE)
  }
  
  plots_rep <- list()
  
  # ==== Replicate-specific analysis ===========================
  
  for (r in reps_here) {
    
    data_rep <- data_cond %>% filter(rep == r)
    
    if (nrow(data_rep) < 3 || n_distinct(data_rep$rate_cal) < 2) next
    
    # Linear regression
    
    fit <- lm(lysis_rate ~ rate_cal, data = data_rep)
    co <- tidy(fit)
    gl <- glance(fit)
    
    b0 <- co$estimate[co$term == "(Intercept)"]
    b1 <- co$estimate[co$term == "rate_cal"]
    R2 <- gl$r.squared
    
    # Regression equation and R-squared labels
    
    formula_lab <- paste0("italic(L)==", fmt(b0), ifelse(b1 >= 0, "+", ""), fmt(b1), "%*%italic(G)")
    R2_lab <- paste0("R^2==", fmt(R2))
    
    x0 <- x_range[1] + 0.05 * diff(x_range)
    y1 <- y_range[2] - 0.08 * diff(y_range)
    y2 <- y_range[2] - 0.18 * diff(y_range)
    
    # Generate scatter plot
    
    p <- ggplot(data_rep, aes(x = rate_cal, y = lysis_rate, color = name)) +
      geom_point(size = 1.5, shape = 16) +
      scale_color_manual(values = color_palette, drop = FALSE) +
      geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, level = 0.95, linewidth = 0.8, color = "black", alpha = 0.15) +
      annotate("text", x = x0, y = y1, label = formula_lab, parse = TRUE, hjust = 0, size = 4) +
      annotate("text", x = x0, y = y2, label = R2_lab, parse = TRUE, hjust = 0, size = 4) +
      coord_cartesian(xlim = x_range, ylim = y_range) +
      labs(x = "Effective growth rate (G)", y = "Lysis rate (L)", title = paste0("Rep ", r)) +
      theme_GL
    
    plots_rep[[paste0("rep", r)]] <- p
    
    # Store regression statistics
    
    model_summary <- data.frame(
      cond_label = cond,
      rep = r,
      carbon = data_rep$carbon[1],
      time = data_rep$time[1],
      ant = data_rep$ant[1],
      concentration = data_rep$concentration[1],
      antcon = data_rep$antcon[1],
      mixtem = data_rep$mixtem[1],
      b0_estimate = b0,
      b0_std.error = co$std.error[co$term == "(Intercept)"],
      b0_p.value = co$p.value[co$term == "(Intercept)"],
      b1_estimate = b1,
      b1_std.error = co$std.error[co$term == "rate_cal"],
      b1_p.value = co$p.value[co$term == "rate_cal"],
      Observations = gl$nobs,
      R2 = gl$r.squared,
      Adjusted_R2 = gl$adj.r.squared,
      Residual_SE = gl$sigma,
      F_statistics = gl$statistic
    )
    
    data9_formula <- bind_rows(data9_formula, model_summary)
  }
  
  # Combine and export replicate-specific plots
  
  if (length(plots_rep) > 0) {
    
    plot_final <- plot_grid(plotlist = plots_rep, ncol = 3)
    
    file_name <- paste0("G_L_relationship_", gsub("[^A-Za-z0-9_]", "_", cond), ".pdf")
    
    ggsave(file_name, plot = plot_final, width = 9, height = 3, units = "in")
  }
}

#write.table(data9_formula, "G_L_fit-all_conditions.txt", sep = "\t", row.names = FALSE, quote = FALSE)