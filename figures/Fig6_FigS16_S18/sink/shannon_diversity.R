# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(cowplot)
library(vegan)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

lysis_data <- read.delim("G_r_L_od_abundance.txt", header = TRUE, comment.char = "#", check.names = FALSE)

merged_lysis_data <- lysis_data %>% dplyr::filter(time != 0, antcon != "Nontreated0")

# ============================================================
# 2. Define experimental conditions and colors
# ============================================================

control_name <- "Nontreated_dilu0"

antibiotics <- c("Carbenicillin300", "Carbenicillin400", "Amoxicillin500", "Amoxicillin600", "Cefotaxime50", "Cefotaxime60")

group_levels <- c(control_name, antibiotics)
selected_times <- c(5, 6, 8)
strain_list <- unique(na.omit(merged_lysis_data$name))

my_colors <- c(
  "Nontreated_dilu0" = "grey60",
  "Carbenicillin300" = "#4292C6",
  "Carbenicillin400" = "#084594",
  "Amoxicillin500" = "#A1D99B",
  "Amoxicillin600" = "#005A32",
  "Cefotaxime50" = "#FD8D3C",
  "Cefotaxime60" = "#D94801"
)

plot_df2 <- merged_lysis_data %>% dplyr::filter(antcon %in% group_levels)

# ============================================================
# 3. Common plot theme and statistical functions
# ============================================================

theme_common <- theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(), strip.text = element_text(color = "black", size = 16), axis.text = element_text(color = "black", size = 16), axis.title = element_text(color = "black", size = 16), legend.position = "right")

significance_label <- function(p) dplyr::case_when(is.na(p) ~ NA_character_, p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

safe_t_test <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NULL)
  tryCatch(stats::t.test(x, y, alternative = "two.sided", var.equal = FALSE), error = function(e) NULL)
}

# ============================================================
# 4. Shannon diversity
# ============================================================

shannon_index <- function(p) {
  if (any(!is.finite(p)) || any(p < 0) || sum(p) <= 0) return(NA_real_)
  p <- p / sum(p)
  p <- p[p > 0]
  -sum(p * log(p))
}

shannon_by_run <- plot_df2 %>%
  dplyr::filter(time %in% c(4, 5, 6, 8)) %>%
  dplyr::group_by(antcon, rep, time, carbon) %>%
  dplyr::summarise(shannon = shannon_index(abundance_cal), .groups = "drop") %>%
  dplyr::mutate(time = factor(time, levels = c(4, 5, 6, 8)), antcon = factor(antcon, levels = group_levels))

shannon_summary <- shannon_by_run %>%
  dplyr::group_by(antcon, time, carbon) %>%
  dplyr::summarise(mean_shannon = mean(shannon, na.rm = TRUE), sd_shannon = sd(shannon, na.rm = TRUE), n = sum(!is.na(shannon)), .groups = "drop")

carbons <- unique(shannon_by_run$carbon)

plots_shannon <- lapply(carbons, function(carb) {
  
  df_run <- shannon_by_run %>% dplyr::filter(carbon == carb)
  df_sum <- shannon_summary %>% dplyr::filter(carbon == carb)
  
  ggplot() +
    geom_jitter(data = df_run, aes(x = time, y = shannon, color = antcon, group = antcon), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), alpha = 0.5, size = 1) +
    geom_col(data = df_sum, aes(x = time, y = mean_shannon, fill = antcon, group = antcon), position = position_dodge(width = 0.8), width = 0.7, color = "black", alpha = 0.7) +
    geom_errorbar(data = df_sum, aes(x = time, ymin = mean_shannon - sd_shannon, ymax = mean_shannon + sd_shannon, group = antcon), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
    scale_fill_manual(values = my_colors, name = "Antibiotic + Conc.") +
    scale_color_manual(values = my_colors, guide = "none") +
    labs(x = "Time (h)", y = "Shannon index", title = paste0("carbon: ", carb)) +
    ylim(0, 2.4) +
    theme_common +
    theme(axis.text = element_text(size = 20), axis.title = element_text(size = 20), plot.title = element_text(hjust = 0.5, size = 20))
})

combined_shannon <- cowplot::plot_grid(plotlist = plots_shannon, ncol = min(2, length(plots_shannon)))

ggsave("Shannon_over_time_by_carbon.pdf", plot = combined_shannon, width = 18 * min(2, length(plots_shannon)), height = 6)

# ============================================================
# 5. Replicate-level growth rate variance
# ============================================================

variance_by_rep <- plot_df2 %>%
  dplyr::filter(time %in% selected_times, is.finite(net_rate), is.finite(rate_cal)) %>%
  dplyr::group_by(carbon, time, antcon, rep) %>%
  dplyr::summarise(n_members = dplyr::n(), net_rate_var = if (dplyr::n() >= 2) var(net_rate) else NA_real_, rate_cal_var = if (dplyr::n() >= 2) var(rate_cal) else NA_real_, .groups = "drop")

variance_summary <- variance_by_rep %>%
  dplyr::group_by(carbon, time, antcon) %>%
  dplyr::summarise(n_reps_net_rate = sum(!is.na(net_rate_var)), net_rate_var_mean = mean(net_rate_var, na.rm = TRUE), net_rate_var_SD = sd(net_rate_var, na.rm = TRUE), n_reps_rate_cal = sum(!is.na(rate_cal_var)), rate_cal_var_mean = mean(rate_cal_var, na.rm = TRUE), rate_cal_var_SD = sd(rate_cal_var, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(time = factor(time, levels = selected_times), antcon = factor(antcon, levels = group_levels)) %>%
  dplyr::arrange(carbon, time, antcon)

net_var_df <- variance_by_rep %>%
  dplyr::select(carbon, time, antcon, rep, net_var = net_rate_var) %>%
  dplyr::mutate(time = factor(time, levels = selected_times), antcon = factor(antcon, levels = group_levels))

# ============================================================
# 6. Net growth rate variance plot
# ============================================================

p_net_var <- ggplot(net_var_df, aes(x = time, y = net_var, color = antcon, group = antcon)) +
  geom_point(aes(group = interaction(antcon, rep)), position = position_jitter(width = 0.05, height = 0), shape = 16) +
  stat_summary(aes(group = antcon), fun = mean, geom = "line", linewidth = 1) +
  facet_wrap(~ carbon, ncol = 2) +
  scale_color_manual(values = my_colors, drop = FALSE) +
  labs(x = "Time (h)", y = "Var(net rate)", color = "Antibiotic + Conc.") +
  theme_common

ggsave("net_rate_variance_vs_Nontreated_dilu0_by_carbon.pdf", plot = p_net_var, width = 6.5, height = 3)

# ============================================================
# 7. Time-specific statistical comparisons of variance
# ============================================================

test_variance_vs_control <- function(df, variance_col) {
  
  df %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::group_modify(~ {
      
      dat <- .x
      
      control_values <- dat %>% dplyr::filter(antcon == control_name) %>% dplyr::pull(dplyr::all_of(variance_col))
      
      treatments <- setdiff(unique(as.character(dat$antcon)), control_name)
      
      purrr::map_dfr(treatments, function(trt) {
        
        treatment_values <- dat %>% dplyr::filter(antcon == trt) %>% dplyr::pull(dplyr::all_of(variance_col))
        
        fit <- safe_t_test(treatment_values, control_values)
        
        tibble::tibble(comparison = paste(control_name, "vs", trt), p.value = if (!is.null(fit)) fit$p.value else NA_real_)
      })
    }) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::mutate(p.adj = p.adjust(p.value, method = "BH"), signif = significance_label(p.adj)) %>%
    dplyr::ungroup()
}

sig_test_net_var <- test_variance_vs_control(net_var_df, "net_var")

write.csv(sig_test_net_var, "sig_test-net_rate_variance_vs_Nontreated_dilu0_by_carbon.csv", row.names = FALSE)

# ============================================================
# 8. Replicate-level relative abundance
# ============================================================

df_rel <- plot_df2 %>%
  dplyr::filter(time %in% c(4, 5, 6, 8), !is.na(name), is.finite(abundance_cal), abundance_cal >= 0) %>%
  dplyr::group_by(carbon, antcon, time, rep) %>%
  dplyr::mutate(sample_total = sum(abundance_cal), abundance_rel = dplyr::if_else(sample_total > 0, abundance_cal / sample_total, NA_real_)) %>%
  dplyr::ungroup() %>%
  dplyr::filter(is.finite(abundance_rel)) %>%
  dplyr::mutate(antcon = factor(antcon, levels = group_levels), carbon = factor(carbon, levels = c("LB", "M9CA")), time = factor(time, levels = c(4, 5, 6, 8)), name = factor(name, levels = strain_list), sample_id = paste(carbon, antcon, time, rep, sep = "__"))

duplicate_check <- df_rel %>%
  dplyr::count(carbon, antcon, time, rep, name) %>%
  dplyr::filter(n > 1)

if (nrow(duplicate_check) > 0) {
  print(duplicate_check)
  stop("Duplicated strain abundance records detected.")
}

relative_abundance_check <- df_rel %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(relative_abundance_sum = sum(abundance_rel), .groups = "drop")

stopifnot(all(abs(relative_abundance_check$relative_abundance_sum - 1) < 1e-8))

replicate_check <- df_rel %>%
  dplyr::distinct(carbon, antcon, time, rep) %>%
  dplyr::count(carbon, time, antcon, name = "n_replicates")

if (any(replicate_check$n_replicates != 3)) warning("At least one condition does not contain exactly three biological replicates.")

df_rep <- df_rel %>%
  dplyr::filter(time %in% selected_times) %>%
  dplyr::mutate(time = factor(time, levels = selected_times))

# ============================================================
# 9. Construct replicate-level community matrices
# ============================================================

make_community_matrix <- function(df) {
  
  wide_df <- df %>%
    dplyr::select(sample_id, carbon, antcon, time, rep, name, abundance_rel) %>%
    tidyr::pivot_wider(names_from = name, values_from = abundance_rel, values_fill = 0)
  
  metadata <- wide_df %>%
    dplyr::select(sample_id, carbon, antcon, time, rep) %>%
    dplyr::mutate(antcon = droplevels(factor(antcon, levels = group_levels)))
  
  community <- wide_df %>%
    dplyr::select(-sample_id, -carbon, -antcon, -time, -rep) %>%
    as.data.frame()
  
  rownames(community) <- metadata$sample_id
  
  stopifnot(all(rownames(community) == metadata$sample_id), all(is.finite(as.matrix(community))), all(rowSums(community) > 0))
  
  list(metadata = metadata, community = community)
}

analysis_sets <- df_rep %>%
  dplyr::distinct(carbon, time) %>%
  dplyr::arrange(carbon, time)

# ============================================================
# 10. PERMANOVA and PERMDISP helper function
# ============================================================

run_permanova_permdisp <- function(df) {
  
  analysis_i <- make_community_matrix(df)
  
  metadata_i <- analysis_i$metadata
  community_i <- analysis_i$community
  
  bray_i <- vegan::vegdist(community_i, method = "bray")
  
  set.seed(12345)
  permanova_i <- vegan::adonis2(bray_i ~ antcon, data = metadata_i, permutations = 9999)
  
  dispersion_i <- vegan::betadisper(bray_i, group = metadata_i$antcon, type = "median", bias.adjust = TRUE)
  
  set.seed(12345)
  permdisp_i <- vegan::permutest(dispersion_i, permutations = 9999)
  
  list(metadata = metadata_i, permanova = permanova_i, permdisp = permdisp_i)
}

# ============================================================
# 11. Global PERMANOVA and PERMDISP
# ============================================================

global_results <- purrr::pmap_dfr(analysis_sets, function(carbon, time) {
  
  df_i <- df_rep %>% dplyr::filter(.data$carbon == .env$carbon, .data$time == .env$time)
  
  present_groups <- unique(as.character(df_i$antcon))
  
  if (!control_name %in% present_groups || sum(present_groups %in% antibiotics) < 1) return(tibble::tibble())
  
  results <- run_permanova_permdisp(df_i)
  
  metadata_i <- results$metadata
  permanova_i <- results$permanova
  permdisp_i <- results$permdisp
  
  group_counts <- table(metadata_i$antcon)
  
  tibble::tibble(carbon = as.character(carbon), time = as.character(time), control_group = control_name, treatment_groups = paste(setdiff(names(group_counts), control_name), collapse = "; "), n_samples = nrow(metadata_i), n_groups = nlevels(metadata_i$antcon), samples_per_group = paste(names(group_counts), as.integer(group_counts), sep = "=", collapse = "; "), permanova_Df = permanova_i$Df[1], permanova_F = permanova_i$F[1], permanova_R2 = permanova_i$R2[1], permanova_p = permanova_i$`Pr(>F)`[1], permdisp_F = permdisp_i$tab[1, "F"], permdisp_p = permdisp_i$tab[1, "Pr(>F)"])
})

write.csv(global_results, "community_composition_global_PERMANOVA_PERMDISP.csv", row.names = FALSE)

# ============================================================
# 12. Bray-Curtis distances between treatment and control
# ============================================================

calc_cross_bc_vs_control <- function(df) {
  
  analysis_sets <- df %>% dplyr::distinct(carbon, time)
  
  purrr::pmap_dfr(analysis_sets, function(carbon, time) {
    
    df_i <- df %>% dplyr::filter(.data$carbon == .env$carbon, .data$time == .env$time)
    
    analysis_i <- make_community_matrix(df_i)
    
    metadata <- analysis_i$metadata
    community <- analysis_i$community
    
    control_ids <- metadata %>% dplyr::filter(antcon == control_name) %>% dplyr::pull(sample_id)
    
    treatment_groups <- setdiff(unique(as.character(metadata$antcon)), control_name)
    
    if (length(control_ids) == 0 || length(treatment_groups) == 0) return(tibble::tibble(carbon = character(), time = character(), antcon = character(), treatment_rep = metadata$rep[0], control_rep = metadata$rep[0], treatment_sample = character(), control_sample = character(), bray_curtis = numeric()))
    
    bray_matrix <- as.matrix(vegan::vegdist(community, method = "bray"))
    
    purrr::map_dfr(treatment_groups, function(treatment_i) {
      
      treatment_ids <- metadata %>% dplyr::filter(antcon == treatment_i) %>% dplyr::pull(sample_id)
      
      tidyr::expand_grid(treatment_sample = treatment_ids, control_sample = control_ids) %>%
        dplyr::mutate(carbon = as.character(.env$carbon), time = as.character(.env$time), antcon = treatment_i, treatment_rep = metadata$rep[match(treatment_sample, metadata$sample_id)], control_rep = metadata$rep[match(control_sample, metadata$sample_id)], bray_curtis = purrr::map2_dbl(treatment_sample, control_sample, ~ bray_matrix[.x, .y])) %>%
        dplyr::select(carbon, time, antcon, treatment_rep, control_rep, treatment_sample, control_sample, bray_curtis)
    })
  })
}

df_bc <- calc_cross_bc_vs_control(df_rel) %>%
  dplyr::mutate(antcon = factor(antcon, levels = antibiotics), carbon = factor(carbon, levels = c("LB", "M9CA")), time = factor(time, levels = c(4, 5, 6, 8)))

distance_count <- df_bc %>%
  dplyr::count(carbon, time, antcon, name = "n_cross_distances")

if (any(distance_count$n_cross_distances != 9)) warning("At least one treatment does not contain exactly nine cross-group distances.")

df_bc_mean <- df_bc %>%
  dplyr::group_by(carbon, antcon, time) %>%
  dplyr::summarise(bray_curtis_mean = mean(bray_curtis, na.rm = TRUE), .groups = "drop")

# ============================================================
# 13. Bray-Curtis dissimilarity between control replicates
# ============================================================

df_control <- df_rel %>%
  dplyr::filter(antcon == control_name, time != 4)

calc_within_control_bc <- function(df, abundance_col = "abundance_cal") {
  
  df %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::group_modify(~ {
      
      df_sub <- .x %>%
        dplyr::group_by(rep, name) %>%
        dplyr::summarise(abundance = mean(.data[[abundance_col]], na.rm = TRUE), .groups = "drop")
      
      mat <- df_sub %>%
        tidyr::pivot_wider(names_from = name, values_from = abundance, values_fill = 0) %>%
        as.data.frame()
      
      rownames(mat) <- mat$rep
      mat$rep <- NULL
      
      if (nrow(mat) < 2) return(tibble::tibble(rep1 = character(), rep2 = character(), pair = character(), bray_curtis = numeric()))
      
      bc_mat <- as.matrix(vegan::vegdist(mat, method = "bray"))
      
      pairs <- combn(rownames(bc_mat), 2, simplify = FALSE)
      
      purrr::map_dfr(pairs, function(x) {
        tibble::tibble(rep1 = x[1], rep2 = x[2], pair = paste(x[1], "vs", x[2]), bray_curtis = bc_mat[x[1], x[2]])
      })
    }) %>%
    dplyr::ungroup()
}

df_control_bc <- calc_within_control_bc(df_control, abundance_col = "abundance_cal")

pair_colors <- c("1 vs 2" = "#0072B2", "1 vs 3" = "#009E73", "2 vs 3" = "#D55E00")

p_control_bc <- ggplot(df_control_bc, aes(x = factor(time), y = bray_curtis, color = pair, group = pair)) +
  geom_point(position = position_jitter(width = 0.08, height = 0), size = 2.8, alpha = 0.9) +
  geom_line(linewidth = 0.8, alpha = 0.7) +
  scale_color_manual(values = pair_colors) +
  facet_wrap(~ carbon, ncol = 2) +
  labs(x = "Time (h)", y = "Bray-Curtis distance between replicates", color = "Replicate pair") +
  theme_common +
  ylim(0, 0.8)

ggsave("BrayCurtis_within_replicate_control.pdf", plot = p_control_bc, width = 8, height = 4)

# ============================================================
# 14. Bray-Curtis dissimilarity of mean community compositions
# ============================================================

df_mean_composition <- plot_df2 %>%
  dplyr::filter(time %in% selected_times) %>%
  dplyr::group_by(carbon, antcon, time, name) %>%
  dplyr::summarise(abundance_cal_mean = mean(abundance_cal, na.rm = TRUE), .groups = "drop")

calc_bc_vs_control <- function(df) {
  
  df %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::group_modify(~ {
      
      mat <- .x %>%
        dplyr::select(antcon, name, abundance_cal_mean) %>%
        tidyr::pivot_wider(names_from = name, values_from = abundance_cal_mean, values_fill = 0) %>%
        as.data.frame()
      
      rownames(mat) <- mat$antcon
      mat$antcon <- NULL
      
      if (!control_name %in% rownames(mat)) return(tibble::tibble(antcon = character(), bray_curtis = numeric()))
      
      control_vec <- mat[control_name, , drop = FALSE]
      
      treatment_groups <- setdiff(rownames(mat), control_name)
      
      if (length(treatment_groups) == 0) return(tibble::tibble(antcon = character(), bray_curtis = numeric()))
      
      purrr::map_dfr(treatment_groups, function(ac) {
        
        bc <- vegan::vegdist(rbind(control_vec, mat[ac, , drop = FALSE]), method = "bray")[1]
        
        tibble::tibble(antcon = ac, bray_curtis = as.numeric(bc))
      })
    }) %>%
    dplyr::ungroup()
}

df_bc_mean_composition <- calc_bc_vs_control(df_mean_composition) %>%
  dplyr::mutate(antcon = factor(antcon, levels = antibiotics), carbon = factor(carbon, levels = c("LB", "M9CA")), time = factor(time, levels = selected_times))

p_bc_mean_composition <- ggplot(df_bc_mean_composition, aes(x = time, y = bray_curtis, color = antcon, group = antcon)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2, shape = 16) +
  facet_wrap(~ carbon, ncol = 2) +
  scale_color_manual(values = my_colors, breaks = antibiotics, drop = FALSE) +
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(x = "Time (h)", y = "Bray-Curtis distance to control", color = "Antibiotic + Conc.") +
  theme_common

ggsave("BrayCurtis_vs_control_by_carbon.pdf", plot = p_bc_mean_composition, width = 8, height = 4)