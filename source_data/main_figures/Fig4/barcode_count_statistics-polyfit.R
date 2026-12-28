# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(ggplot2)
library(cowplot)
library(scales)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
file_path <- getwd()

data_1 <- read.delim("Calibrated-growth_rate-abundance-coculture.txt", header = TRUE, sep = "\t", row.names = NULL)
data_13 <- data_1 %>% mutate(antcon = paste0(ant, concentration))

# ============================================================
# 2. Select experimental conditions
# ============================================================

antcon_i <- "Carbenicillin70"
carbon_i <- "M9CA"
rep_i <- 2

data8_cleaned <- data_13 %>% filter(antcon == antcon_i, carbon == carbon_i, rep == rep_i)

strain_list <- unique(na.omit(data8_cleaned$name))
time_list2 <- c(5, 6)

condition_label <- paste0(antcon_i, "-", carbon_i, "-rep", rep_i)

stopifnot(nrow(data8_cleaned) > 0)

# ============================================================
# 3. Define common plot themes
# ============================================================

theme_common <- theme(
  plot.background = element_blank(),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
  axis.line = element_blank(),
  axis.ticks = element_line(color = "black", linewidth = 0.8),
  axis.text = element_text(color = "black", size = 18),
  axis.title = element_text(color = "black", size = 18),
  plot.title = element_text(hjust = 0.5, size = 18),
  legend.position = "none"
)

theme_no_axis <- theme(
  axis.title = element_blank(),
  axis.text = element_blank(),
  axis.ticks = element_blank()
)

# ============================================================
# 4. Community biomass dynamics
# ============================================================

data_od <- data8_cleaned %>% filter(name == "k1", time != 0, is.finite(od_well))

data_od_summary <- data_od %>%
  group_by(time) %>%
  summarise(mean_od_well = mean(od_well, na.rm = TRUE), sd_od_well = sd(od_well, na.rm = TRUE), .groups = "drop")

od_well_max <- max(data_od$od_well, na.rm = TRUE)
p_od <- ggplot(data_od_summary, aes(x = time, y = mean_od_well)) +
  geom_point(size = 2) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = mean_od_well - sd_od_well, ymax = mean_od_well + sd_od_well), width = 0.2, linewidth = 0.4) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
  labs(x = "Time (h)", y = "OD600") +
  ylim(0, 1.2 * od_well_max) +
  theme_common
ggsave(paste0("Community_OD_time-in_", condition_label, ".pdf"), plot = p_od, width = 4, height = 4)

# ============================================================
# 5. Individual population effective growth rate dynamics
# ============================================================

data_G <- data8_cleaned %>% filter(is.finite(time), is.finite(rate_cal))

rate_cal_max <- max(data_G$rate_cal, na.rm = TRUE)
rate_cal_min <- min(data_G$rate_cal, na.rm = TRUE)
time_max <- max(data_G$time, na.rm = TRUE)

plots <- list()

for (k in seq_along(strain_list)) {
  
  data_strain <- data_G %>% filter(name == strain_list[[k]])
  
  if (nrow(data_strain) == 0) next
  
  p <- ggplot(data_strain, aes(x = time, y = rate_cal)) +
    geom_point(size = 1.5) +
    geom_line(linewidth = 0.8, color = "black") +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    labs(x = "Time (h)", y = "G", title = strain_list[[k]]) +
    xlim(3.5, time_max) +
    ylim(0.95*rate_cal_min, 1.05 * rate_cal_max) +
    theme_common +
    theme_no_axis +
    theme(plot.title = element_text(hjust = 0.5, size = 20))
  
  plots[[strain_list[[k]]]] <- p
}

p_G <- plot_grid(plotlist = plots, ncol = 10)

ggsave(paste0("Individual_population-G_time-in_", condition_label, ".pdf"), plot = p_G, width = 16, height = 10)

# ============================================================
# 6. Fit cubic polynomial models to population biomass
# ============================================================

data_fit <- data8_cleaned %>%
  filter(time >= 4, is.finite(time), is.finite(ln_od_cal))

data8_plate_formula <- data_fit %>%
  group_by(carbon, antcon, ant, concentration, name, rep) %>%
  filter(n_distinct(time) >= 4) %>%
  nest() %>%
  mutate(model = map(data, ~ lm(ln_od_cal ~ poly(time, 3, raw = TRUE), data = .x)), td = map(model, broom::tidy), gl = map(model, broom::glance)) %>%
  select(-data, -model) %>%
  unnest(td) %>%
  mutate(term = recode(term, "(Intercept)" = "c0", "poly(time, 3, raw = TRUE)1" = "c1", "poly(time, 3, raw = TRUE)2" = "c2", "poly(time, 3, raw = TRUE)3" = "c3")) %>%
  pivot_wider(names_from = term, values_from = c(estimate, std.error, statistic, p.value), names_glue = "{term}_{.value}") %>%
  unnest_wider(gl) %>%
  rename(Observations = nobs, R2 = r.squared, Adjusted_R2 = adj.r.squared, Residual_SE = sigma, F_statistics = statistic) %>%
  select(carbon, antcon, ant, concentration, name, rep,
         c0_estimate, c0_std.error, c0_statistic, c0_p.value,
         c1_estimate, c1_std.error, c1_statistic, c1_p.value,
         c2_estimate, c2_std.error, c2_statistic, c2_p.value,
         c3_estimate, c3_std.error, c3_statistic, c3_p.value,
         Observations, R2, Adjusted_R2, Residual_SE, F_statistics) %>%
  ungroup()


# ============================================================
# 7. Individual population biomass dynamics
# ============================================================

ln_od_cal_max <- max(data_fit$ln_od_cal, na.rm = TRUE)
ln_od_cal_min <- min(data_fit$ln_od_cal, na.rm = TRUE)
time_max <- max(data_fit$time, na.rm = TRUE)

plots <- list()

for (k in seq_along(strain_list)) {
  
  data_strain <- data_fit %>% filter(name == strain_list[[k]])
  
  if (n_distinct(data_strain$time) < 4) next
  
  p <- ggplot(data_strain, aes(x = time, y = ln_od_cal)) +
    geom_point(size = 1.5) +
    geom_smooth(method = "lm", formula = y ~ poly(x, 3, raw = TRUE), se = FALSE, color = "#33498C", linewidth = 0.8) +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    labs(x = "Time (h)", y = "ln(OD600)", title = strain_list[[k]]) +
    xlim(3.5, time_max) +
    ylim(ln_od_cal_min, ln_od_cal_max) +
    theme_common +
    theme_no_axis +
    theme(plot.title = element_text(hjust = 0.5, size = 16))
  
  plots[[strain_list[[k]]]] <- p
}

p_biomass <- plot_grid(plotlist = plots, ncol = 10)
ggsave(paste0("Individual_population-od_time-in_", condition_label, ".pdf"), plot = p_biomass, width = 16, height = 10)

# ============================================================
# 8. Calculate net growth and lysis rates
# ============================================================

lysis_data1 <- inner_join(
  data8_cleaned,
  data8_plate_formula %>% select(carbon, antcon, ant, concentration, name, rep, c1_estimate, c2_estimate, c3_estimate),
  by = c("carbon", "antcon", "ant", "concentration", "name", "rep")
)

lysis_data4 <- lysis_data1 %>%
  mutate(net_rate = c1_estimate + 2 * c2_estimate * time + 3 * c3_estimate * time^2) %>%
  mutate(net_rate = ifelse(time == 0, rate_cal, net_rate)) %>%
  mutate(lysis_rate = rate_cal - net_rate) %>%
  mutate(lysis_rate = ifelse(time == 0, 0, lysis_rate)) %>%
  mutate(lysis_rate = pmax(lysis_rate, 0))

#write.table(lysis_data4, paste0("G_g_L-", condition_label, ".txt"), sep = "\t", row.names = FALSE, quote = FALSE)

merged_lysis_data <- lysis_data4 %>% filter(time != 0)

# ============================================================
# 9. Individual population lysis rate dynamics
# ============================================================

data_L <- merged_lysis_data %>% filter(time >= 4, is.finite(lysis_rate))

lysis_rate_max <- max(data_L$lysis_rate, na.rm = TRUE)
lysis_rate_min <- min(data_L$lysis_rate, na.rm = TRUE)
time_max <- max(data_L$time, na.rm = TRUE)

plots <- list()

for (k in seq_along(strain_list)) {
  
  data_strain <- data_L %>% filter(name == strain_list[[k]])
  
  if (nrow(data_strain) == 0) next
  
  p <- ggplot(data_strain, aes(x = time, y = lysis_rate)) +
    geom_point(size = 1.5) +
    geom_line(linewidth = 0.8, color = "black") +
    geom_vline(xintercept = 4, linetype = "dashed", color = "black") +
    labs(x = "Time (h)", y = "L", title = strain_list[[k]]) +
    xlim(3.5, time_max) +
    ylim(lysis_rate_min, lysis_rate_max) +
    theme_common +
    theme_no_axis +
    theme(plot.title = element_text(hjust = 0.5, size = 20))
  
  plots[[strain_list[[k]]]] <- p
}

p_L <- plot_grid(plotlist = plots, ncol = 10)

ggsave(paste0("Individual_population-L_time-in_", condition_label, ".pdf"), plot = p_L, width = 16, height = 10)

# ============================================================
# 10. Assign strain colors based on monoculture growth rates
# ============================================================

data_mono <- read.delim("G_g_L-mono_250804.txt", header = TRUE, sep = "\t", row.names = NULL)

strain_mono_rate <- data_mono %>%
  filter(time == 4, is.finite(rate_cal)) %>%
  group_by(name) %>%
  summarise(mean_rate_cal = mean(rate_cal, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_rate_cal)

strain_mono_rate$color <- col_numeric(palette = c("#2b83ba", "#fff3b0", "#d7191c"), domain = range(strain_mono_rate$mean_rate_cal))(strain_mono_rate$mean_rate_cal)

color_palette <- setNames(strain_mono_rate$color, strain_mono_rate$name)

# ============================================================
# 11. Relationship between effective growth and lysis rates
# ============================================================

time_i <- 6
data_time <- merged_lysis_data %>% filter(time == time_i, is.finite(rate_cal), is.finite(lysis_rate))
ant_i <- unique(data_time$ant)
concentration_i <- unique(data_time$concentration)
x_range <- c(0, 0.6)
y_range <- c(0, 1.25)

# ==== Linear regression =====================================

fit <- lm(lysis_rate ~ rate_cal, data = data_time)
co <- broom::tidy(fit)
gl <- broom::glance(fit)

b0 <- co$estimate[co$term == "(Intercept)"]
b1 <- co$estimate[co$term == "rate_cal"]
R2 <- gl$r.squared

data9_formula <- data.frame(
  carbon = carbon_i,
  time = time_i,
  ant = ant_i,
  concentration = concentration_i,
  antcon = antcon_i,
  rep = rep_i,
  b0_estimate = co$estimate[co$term == "(Intercept)"],
  b0_std.error = co$std.error[co$term == "(Intercept)"],
  b0_statistic = co$statistic[co$term == "(Intercept)"],
  b0_p.value = co$p.value[co$term == "(Intercept)"],
  b1_estimate = co$estimate[co$term == "rate_cal"],
  b1_std.error = co$std.error[co$term == "rate_cal"],
  b1_statistic = co$statistic[co$term == "rate_cal"],
  b1_p.value = co$p.value[co$term == "rate_cal"],
  Observations = gl$nobs,
  R2 = gl$r.squared,
  Adjusted_R2 = gl$adj.r.squared,
  Residual_SE = gl$sigma,
  F_statistics = gl$statistic
)

# ==== Regression equation and R-squared labels ==============

formula_lab <- paste0("italic(L)==", sprintf("%.3f", b0), ifelse(b1 >= 0, "+", ""), sprintf("%.3f", b1), "%*%italic(G)")
R2_lab <- paste0("R^2==", sprintf("%.3f", R2))

x0 <- x_range[1] + 0.05 * diff(x_range)
y1 <- y_range[2] - 0.08 * diff(y_range)
y2 <- y_range[2] - 0.18 * diff(y_range)

# ==== Generate scatter plot =================================

p_GL <- ggplot(data_time, aes(x = rate_cal, y = lysis_rate, color = name)) +
  geom_point(size = 2, shape = 16) +
  scale_color_manual(values = color_palette, drop = FALSE) +
  coord_cartesian(xlim = x_range, ylim = y_range) +
  labs(x = "Effective growth rate (G)", y = "Lysis rate (L)", title = paste0(time_i, " h")) +
  theme_common +
  theme(axis.text = element_text(color = "black", size = 14),
        axis.title = element_text(color = "black", size = 14),
        plot.title = element_text(hjust = 0.5, size = 20))

if (concentration_i != 0) {
  p_GL <- p_GL + geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, level = 0.95, linewidth = 0.8, color = "black", alpha = 0.15)
}

p_GL <- p_GL +
  annotate("text", x = x0, y = y1, label = formula_lab, parse = TRUE, hjust = 0, size = 5) +
  annotate("text", x = x0, y = y2, label = R2_lab, parse = TRUE, hjust = 0, size = 5)

# ==== Export figure and regression parameters ===============

ggsave(paste0("relationship-G_L-in_", condition_label, "-6h.pdf"), plot = p_GL, width = 4, height = 4)
#write.table(data9_formula, paste0("G_L_fit-", condition_label, "-6h.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

