# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(broom)
library(cowplot)
library(vegan)
library(lmerTest)
library(emmeans)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
lysis_data <- read.delim("G_r_L_od_abundance.txt", header = TRUE, comment.char = "#", check.names = FALSE)
merged_lysis_data <- lysis_data %>% filter(time != 0, antcon!="Nontreated0")

# ============================================================
# 2. Define experimental conditions and colors
# ============================================================
control_name <- "Nontreated_dilu0"
antibiotics <- c("Carbenicillin300", "Carbenicillin400", "Amoxicillin500", "Amoxicillin600", "Cefotaxime50", "Cefotaxime60")

group_levels <- c(control_name, antibiotics)
antcon_levels <- group_levels
antcon_list <- unique(na.omit(merged_lysis_data$antcon))
carbon_list <- c("M9CA", "LB")
strain_list <- unique(na.omit(merged_lysis_data$name))
reps_here <- sort(unique(na.omit(merged_lysis_data$rep)))

time_list2 <- c(5, 6)

color_palette <- c("#728245", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#E69F00", "#DC0000", "#631c17", "#B09C85", "#6F99AD")

stopifnot(length(strain_list) == length(color_palette))
color_palette <- setNames(color_palette, strain_list)

# ============================================================
# 3. Common plot themes and helper functions
# ============================================================
theme_GL <- theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.line = element_blank(), panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA), axis.ticks = element_line(color = "black", linewidth = 0.8), axis.title = element_text(size = 14, face = "plain", color = "black"), axis.text = element_text(size = 14, color = "black"), plot.title = element_text(size = 14, hjust = 0.5), legend.position = "none")

theme_no_axis <- theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank())


fmt <- function(x) formatC(x, format = "f", digits = 3)

significance_label <- function(p) case_when(is.na(p) ~ NA_character_, p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
significance_label_4 <- function(p) case_when(is.na(p) ~ NA_character_, p < 0.0001 ~ "****", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

safe_t_test <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NULL)
  tryCatch(t.test(x, y, alternative = "two.sided", var.equal = FALSE), error = function(e) NULL)
}

# ============================================================
# 4. Relationship between effective growth and lysis rates
# ============================================================
merged_lysis_data_1 <- merged_lysis_data %>% filter(antcon!="Non_treated_dilu0",antcon!="Nontreated_dilu0", (carbon == "LB" & time == 5) | (carbon == "M9CA" & time == 6))
get_axis_ranges <- function(df) {
  ant_i <- unique(df$ant)[1]
  
  if (ant_i == "Carbenicillin") {
    x_range <- c(0, 2.5)
    y_range <- c(0, 3.5)
  } else if (ant_i %in% c("Amoxicillin", "Cefotaxime")) {
    x_range <- c(0, 2)
    y_range <- c(0, 3.5)
  } else if (ant_i %in% c("Non_treated_dilu",  "Nontreated_dilu")) {
    x_range <- c(0, 1.5)
    y_range <- c(0, 2)
  } else {
    x_range <- range(c(0, max(df$rate_cal, na.rm = TRUE)))
    y_range <- range(c(0, max(df$lysis_rate, na.rm = TRUE)))
  }
  
  list(x_range = x_range, y_range = y_range)
}

data9_formula <- data.frame()

for (time_i in time_list2) {
  
  plots_by_carbon <- setNames(lapply(carbon_list, function(x) list()), carbon_list)
  
  for (antcon_i in antcon_list) {
    
    data_cond_all <- merged_lysis_data_1 %>% filter(time == time_i, antcon == antcon_i, is.finite(rate_cal), is.finite(lysis_rate))
    if (nrow(data_cond_all) == 0) next
    
    plots_carbon <- list()
    
    for (carbon_i in carbon_list) {
      
      data_cond <- data_cond_all %>% filter(carbon == carbon_i)
      
      if (nrow(data_cond) == 0) next
      
      axis_ranges <- get_axis_ranges(data_cond)
      x_range <- axis_ranges$x_range
      y_range <- axis_ranges$y_range
      
      plots_rep <- list()
      plots_rep_no_axis <- list()
      
      for (r in reps_here) {
        
        data_rep <- data_cond %>% filter(rep == r)
        
        if (nrow(data_rep) < 3 || n_distinct(data_rep$rate_cal) < 2) next
        
        fit <- lm(lysis_rate ~ rate_cal, data = data_rep)
        co <- tidy(fit)
        gl <- glance(fit)
        
        b0 <- co$estimate[co$term == "(Intercept)"]
        b1 <- co$estimate[co$term == "rate_cal"]
        R2 <- gl$r.squared
        
        formula_lab <- paste0("italic(L)==", fmt(b0), ifelse(b1 >= 0, "+", ""), fmt(b1), "%*%italic(G)")
        R2_lab <- paste0("R^2==", fmt(R2))
        
        p <- ggplot(data_rep, aes(x = rate_cal, y = lysis_rate, color = name)) +
          geom_point(size = 2.5, shape = 16) +
          geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, color = "black", linewidth = 0.8, alpha = 0.15) +
          scale_color_manual(values = color_palette, drop = FALSE) +
          coord_cartesian(xlim = x_range, ylim = y_range) +
          annotate("text", x = x_range[1] + 0.05 * diff(x_range), y = y_range[2] - 0.08 * diff(y_range), label = formula_lab, parse = TRUE, hjust = 0, size = 4) +
          annotate("text", x = x_range[1] + 0.05 * diff(x_range), y = y_range[2] - 0.18 * diff(y_range), label = R2_lab, parse = TRUE, hjust = 0, size = 4) +
          labs(x = "Effective growth rate (G)", y = "Lysis rate (L)", title = paste0(carbon_i, "_rep", r)) +
          theme_GL
        
        plots_rep[[paste0("Rep", r)]] <- p
        
        plots_rep_no_axis[[paste0("Rep", r)]] <- p + labs(title = paste0(antcon_i, "_rep", r)) + theme_no_axis
        
        model_summary <- tibble(
          carbon = carbon_i,
          ant = data_rep$ant[1],
          concentration = data_rep$concentration[1],
          antcon = antcon_i,
          rep = r,
          time = time_i,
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
      
      if (length(plots_rep) > 0) {
        plots_carbon[[carbon_i]] <- plot_grid(plotlist = plots_rep, nrow = 1, ncol = length(reps_here))
        plots_by_carbon[[carbon_i]][[antcon_i]] <- plot_grid(plotlist = plots_rep_no_axis, nrow = 1, ncol = length(reps_here))
      }
    }
    
    if (length(plots_carbon) > 0) {
      plot_final <- plot_grid(plotlist = plots_carbon, ncol = 1)
      #ggsave(paste0("G_L_relationship_", antcon_i, "_", time_i, "h.pdf"), plot = plot_final, width = 2.8 * length(reps_here), height = 3 * length(plots_carbon))
    }
  }
  
  for (carbon_i in carbon_list) {
    
    plots_antcon <- plots_by_carbon[[carbon_i]]
    
    if (length(plots_antcon) == 0) next
    
    plot_final <- plot_grid(plotlist = plots_antcon, ncol = 1)
    
    ggsave(paste0("G_L_relationship_", carbon_i, "_", time_i, "h.pdf"), plot = plot_final, width = 2.8 * length(reps_here), height = 3 * length(plots_antcon))
  }
}
#write.table(data9_formula, "G_L_fit-all_conditions.txt", sep = "\t", row.names = FALSE, quote = FALSE)



library(dplyr)
library(ggplot2)
library(cowplot)

# ============================================================
# 1. Select experimental conditions
# ============================================================

antcon_list <- c("Carbenicillin300", "Carbenicillin400", "Amoxicillin500", "Amoxicillin600", "Cefotaxime50", "Cefotaxime60")

ant_list <- c("Carbenicillin", "Amoxicillin", "Cefotaxime")

color_palette_2 <- c("#FA9024", "#b22222")

data8_cleaned_sorted_1 <- lysis_data %>%
  dplyr::filter(name == "KL1", time != 0, antcon %in% antcon_list, is.finite(od_well))

carbon_list <- unique(na.omit(data8_cleaned_sorted_1$carbon))

# ============================================================
# 2. Calculate mean and SD of community OD
# ============================================================

data_od_summary <- data8_cleaned_sorted_1 %>%
  dplyr::group_by(carbon, ant, concentration, time) %>%
  dplyr::summarise(mean_od_well = mean(od_well, na.rm = TRUE), sd_od_well = sd(od_well, na.rm = TRUE), .groups = "drop")

# ============================================================
# 3. Define common plot theme
# ============================================================

theme_common <- theme(plot.background = element_blank(), panel.grid = element_blank(), panel.background = element_blank(), panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA), axis.line = element_blank(), axis.ticks = element_line(color = "black", linewidth = 0.8), axis.text = element_text(color = "black", size = 18), axis.title = element_text(color = "black", size = 18), plot.title = element_text(hjust = 0.5, size = 18))

# ============================================================
# 4. Community biomass dynamics
# ============================================================

for (carbon_i in carbon_list) {
  
  data_carbon <- data_od_summary %>% dplyr::filter(carbon == carbon_i)
  
  od_well_max <- max(data8_cleaned_sorted_1$od_well[data8_cleaned_sorted_1$carbon == carbon_i], na.rm = TRUE)
  
  plots <- list()
  
  for (ant_i in ant_list) {
    
    data_plot <- data_carbon %>% dplyr::filter(ant == ant_i)
    
    if (nrow(data_plot) == 0) next
    
    concentration_levels <- sort(unique(as.numeric(as.character(data_plot$concentration))))
    
    color_map <- setNames(color_palette_2[seq_along(concentration_levels)], as.character(concentration_levels))
    
    data_plot <- data_plot %>% dplyr::mutate(concentration = factor(concentration, levels = concentration_levels))
    
    p <- ggplot(data_plot, aes(x = time, y = mean_od_well, color = concentration, group = concentration)) +
      geom_point(size = 2, shape = 16) +
      geom_line(linewidth = 0.8) +
      geom_errorbar(aes(ymin = mean_od_well - sd_od_well, ymax = mean_od_well + sd_od_well), width = 0.4, alpha = 0.8, linewidth = 0.4) +
      scale_color_manual(values = color_map) +
      geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
      coord_cartesian(ylim = c(0, 2 * od_well_max)) +
      labs(x = "Time (h)", y = "OD600", color = "Concentration", title = ant_i) +
      theme_common
    
    plots[[ant_i]] <- p
  }
  
  if (length(plots) == 0) next
  
  p_combined <- cowplot::plot_grid(plotlist = plots, ncol = length(ant_list))
  
  figurename <- paste0("Community_OD_time-in_", carbon_i, ".pdf")
  
  ggsave(figurename, plot = p_combined, width = 13, height = 3)
}