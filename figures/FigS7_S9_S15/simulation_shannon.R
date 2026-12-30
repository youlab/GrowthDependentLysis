# ============================================================
# 1. Load packages and set working directory
# ============================================================

library(rstudioapi)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# ============================================================
# 2. Define common plot theme
# ============================================================

theme_common <- theme_classic() +
  theme(axis.title = element_text(size = 18, color = "black"), axis.text = element_text(size = 14, color = "black"), legend.title = element_text(size = 16, color = "black"), legend.text = element_text(size = 14, color = "black"), plot.title = element_text(size = 20, hjust = 0.5, color = "black"), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8), panel.background = element_blank(), plot.background = element_blank(), axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"), legend.key = element_blank())

# ============================================================
# 3. Simulation settings
# ============================================================

set.seed(42)

n <- 57
Gi <- rnorm(n, mean = 0.5, sd = 1)

sigma_selected <- c(0, 0.5, 1, 1.5, 2)

# ============================================================
# 4. Density distributions of net rates
# ============================================================

density_df <- data.frame()

for (sigma in sigma_selected) {
  
  net_rate <- (1 - sigma) * Gi
  
  density_df <- rbind(density_df, data.frame(value = net_rate, sigma = factor(sigma)))
}

density_df$sigma <- factor(density_df$sigma, levels = sigma_selected)

p_density <- ggplot(density_df, aes(x = value, color = sigma)) +
  geom_density(linewidth = 1.2) +
  scale_color_brewer(palette = "Blues", direction = 1) +
  labs(x = expression((1 - sigma) * G[i]), y = "Density", color = expression(sigma)) +
  theme_common

ggsave("Density_net_rate_simulation.pdf", plot = p_density, width = 5, height = 4)

# ============================================================
# 5. Net rate variance as a function of sigma
# ============================================================

var_Gi <- var(Gi)

sigma_vals <- seq(0, 2, by = 0.05)

variance_df <- data.frame()

for (sigma in sigma_vals) {
  
  net_rate <- (1 - sigma) * Gi
  
  variance_df <- rbind(variance_df, data.frame(sigma = sigma, variance = var(net_rate)))
}

p_variance <- ggplot(variance_df, aes(x = sigma, y = variance)) +
  geom_point(size = 2.5, color = "#377EB8") +
  geom_line(linewidth = 1, color = "#377EB8") +
  geom_hline(yintercept = var_Gi, linetype = "dashed", linewidth = 0.8, color = "black") +
  annotate("text", x = Inf, y = Inf, label = "Var(G)", hjust = 1.1, vjust = 1.5, size = 4, color = "black") +
  labs(x = expression(sigma), y = "Variance") +
  theme_common

ggsave("Variance_vs_sigma_simulation.pdf", plot = p_variance, width = 4, height = 4)

# ============================================================
# 6. Simulation of Shannon diversity dynamics
# ============================================================

Gi_shannon <- seq(0.2, 0.8, length.out = n)

sigma_set <- c(0, 0.5, 1)

time <- seq(0, 10, by = 0.5)
dt <- 0.5

shannon_df <- data.frame()

for (sigma in sigma_set) {
  
  S <- rep(1, n)
  
  net_rate <- (1 - sigma) * Gi_shannon
  
  for (t in time) {
    
    relative_abundance <- S / sum(S)
    
    Shannon <- -sum(relative_abundance * log(relative_abundance))
    
    shannon_df <- rbind(shannon_df, data.frame(time = t, Shannon = Shannon, sigma = factor(sigma)))
    
    S <- S * exp(net_rate * dt)
  }
}

shannon_df$sigma <- factor(shannon_df$sigma, levels = sigma_set)

p_shannon <- ggplot(shannon_df, aes(x = time, y = Shannon, color = sigma)) +
  geom_line(linewidth = 1.2) +
  scale_color_brewer(palette = "Blues", direction = 1, name = expression(sigma)) +
  ylim(0, 4.1) +
  labs(x = "Time", y = "Shannon diversity") +
  theme_common

ggsave("Mechanistic_Shannon_simulation.pdf", plot = p_shannon, width = 5, height = 4)