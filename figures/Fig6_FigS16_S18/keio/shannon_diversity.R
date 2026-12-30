# ============================================================
# 1. Load packages and input data
# ============================================================

library(rstudioapi)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(vegan)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
df_position <- read.csv("./barcode_strain_allocation.csv",header=TRUE) 
strain_list <- na.omit(as.vector(unique(df_position$name))) 
plot_df1 <- read.delim("G_r_L_od_abundance.txt", header = TRUE, sep = "\t", row.names = NULL)
plot_df2 <- plot_df1 %>% filter(time != 0)

# ============================================================
# 2. Define treatment groups and colors
# ============================================================

control_name <- "Non_treated_dilu0"

antibiotics <- c("Carbenicillin50", "Carbenicillin70", "Carbenicillin90",
                 "Amoxicillin24", "Amoxicillin27", "Amoxicillin30",
                 "Cefotaxime6", "Cefotaxime8", "Cefotaxime10",
                 "Cefotaxime12", "Cefotaxime14", "Cefotaxime16")

group_levels <- c(control_name, antibiotics)

color_map <- c(
  "Non_treated_dilu0" = "grey60",
  "Carbenicillin50" = "#9ECAE1",
  "Carbenicillin70" = "#4292C6",
  "Carbenicillin90" = "#084594",
  "Amoxicillin24" = "#A1D99B",
  "Amoxicillin27" = "#41AB5D",
  "Amoxicillin30" = "#005A32",
  "Cefotaxime6" = "#FDBE85",
  "Cefotaxime8" = "#FD8D3C",
  "Cefotaxime10" = "#D94801",
  "Cefotaxime12" = "#FDBE85",
  "Cefotaxime14" = "#FD8D3C",
  "Cefotaxime16" = "#D94801"
)

antcon_levels <- names(color_map)

theme_common <- theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 16),
        axis.title = element_text(color = "black", size = 16),
        strip.text = element_text(color = "black", size = 16),
        legend.position = "right")

# ============================================================
# 3. Calculate Shannon diversity and evenness
# ============================================================

shannon_index <- function(p) {
  p <- p[p > 0]
  -sum(p * log(p))
}
shannon_by_run <- plot_df2 %>%
  dplyr::filter(time %in% c(4, 5, 6, 8), antcon %in% antcon_levels) %>%
  dplyr::group_by(ant, concentration, antcon, rep, time, carbon, date) %>%
  dplyr::summarise(shannon = shannon_index(abundance_cal / sum(abundance_cal)), richness = sum(abundance_cal > 0), .groups = "drop") %>%
  dplyr::mutate(evenness = dplyr::if_else(richness > 1, shannon / log(richness), NA_real_), time = factor(time, levels = c(4, 5, 6, 8)), antcon = factor(antcon, levels = antcon_levels))
shannon_summary <- shannon_by_run %>%
  dplyr::group_by(antcon, time, carbon) %>%
  dplyr::summarise(mean_shannon = mean(shannon, na.rm = TRUE), sd_shannon = sd(shannon, na.rm = TRUE), n = sum(!is.na(shannon)), .groups = "drop")
carbons <- unique(shannon_by_run$carbon)
# ============================================================
# 4. Shannon diversity bar plots
# ============================================================

plots_shannon_bar <- lapply(carbons, function(carb) {
  
  df_run <- shannon_by_run %>% dplyr::filter(carbon == carb)
  df_sum <- shannon_summary %>% dplyr::filter(carbon == carb)
  
  ggplot() +
    geom_jitter(data = df_run, aes(x = time, y = shannon, color = antcon, group = antcon), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), alpha = 0.5, size = 1) +
    geom_col(data = df_sum, aes(x = time, y = mean_shannon, fill = antcon, group = antcon), position = position_dodge(width = 0.8), width = 0.7, color = "black", alpha = 0.75) +
    geom_errorbar(data = df_sum, aes(x = time, ymin = mean_shannon - sd_shannon, ymax = mean_shannon + sd_shannon, group = antcon), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
    scale_fill_manual(values = color_map, drop = FALSE, name = "Antibiotic + Conc.") +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Time (h)", y = "Shannon index", title = paste0("carbon: ", carb)) +
    coord_cartesian(ylim = c(0, 4)) +
    theme_common +
    theme(axis.text = element_text(color = "black", size = 18), axis.title = element_text(color = "black", size = 20), plot.title = element_text(hjust = 0.5, size = 20))
})

combined_shannon_bar <- patchwork::wrap_plots(plots_shannon_bar, ncol = min(2, length(plots_shannon_bar)))

ggsave("Shannon_bar_over_time_by_carbon.pdf", plot = combined_shannon_bar, width = 18 * length(plots_shannon_bar), height = 6)


# ============================================================
# 8. Prepare replicate-level community composition
# ============================================================

df_rep <- plot_df2 %>%
  dplyr::filter(time %in% c(5, 6, 8), antcon %in% group_levels, !is.na(name), is.finite(abundance_cal), abundance_cal >= 0) %>%
  dplyr::group_by(carbon, antcon, time, rep) %>%
  dplyr::mutate(sample_total = sum(abundance_cal), abundance_rel = dplyr::if_else(sample_total > 0, abundance_cal / sample_total, NA_real_)) %>%
  dplyr::ungroup() %>%
  dplyr::filter(is.finite(abundance_rel)) %>%
  dplyr::mutate(carbon = factor(carbon, levels = c("LB", "M9CA")), antcon = factor(antcon, levels = group_levels), time = factor(time, levels = c(5, 6, 8)), name = factor(name, levels = strain_list), sample_id = paste(carbon, antcon, time, rep, sep = "__"))

duplicate_check <- df_rep %>%
  dplyr::count(carbon, antcon, time, rep, name) %>%
  dplyr::filter(n > 1)

if (nrow(duplicate_check) > 0) {
  print(duplicate_check)
  stop("Duplicate strain abundance records detected.")
}

replicate_check <- df_rep %>%
  dplyr::distinct(carbon, antcon, time, rep) %>%
  dplyr::count(carbon, time, antcon, name = "n_replicates")

if (any(replicate_check$n_replicates != 3)) {
  warning("At least one condition does not contain exactly three biological replicates.")
}

# ============================================================
# 9. Construct community matrix
# ============================================================

make_community_matrix <- function(df) {
  
  wide_df <- df %>%
    dplyr::select(sample_id, carbon, antcon, time, rep, name, abundance_rel) %>%
    tidyr::pivot_wider(names_from = name, values_from = abundance_rel, values_fill = 0)
  
  metadata <- wide_df %>% dplyr::select(sample_id, carbon, antcon, time, rep)
  
  community <- wide_df %>% dplyr::select(-sample_id, -carbon, -antcon, -time, -rep) %>% as.data.frame()
  
  rownames(community) <- metadata$sample_id
  
  stopifnot(nrow(metadata) == nrow(community), all(metadata$sample_id == rownames(community)))
  
  list(metadata = metadata, community = community)
}

analysis_sets <- df_rep %>%
  dplyr::distinct(carbon, time) %>%
  dplyr::arrange(carbon, time)

# ============================================================
# 10. Global PERMANOVA and PERMDISP
# ============================================================

global_results <- purrr::pmap_dfr(analysis_sets, function(carbon, time) {
  
  df_i <- df_rep %>% dplyr::filter(.data$carbon == .env$carbon, .data$time == .env$time)
  
  present_groups <- unique(as.character(df_i$antcon))
  
  if (!control_name %in% present_groups || sum(present_groups %in% antibiotics) < 1) return(data.frame())
  
  analysis_i <- make_community_matrix(df_i)
  metadata_i <- analysis_i$metadata
  community_i <- analysis_i$community
  
  metadata_i$antcon <- droplevels(metadata_i$antcon)
  
  bray_i <- vegan::vegdist(community_i, method = "bray")
  
  set.seed(12345)
  permanova_i <- vegan::adonis2(bray_i ~ antcon, data = metadata_i, permutations = 9999)
  
  dispersion_i <- vegan::betadisper(bray_i, group = metadata_i$antcon, type = "median", bias.adjust = TRUE)
  
  set.seed(12345)
  permdisp_i <- vegan::permutest(dispersion_i, permutations = 9999)
  
  group_counts <- table(metadata_i$antcon)
  
  data.frame(carbon = as.character(carbon),
             time = as.character(time),
             control_group = control_name,
             treatment_groups = paste(setdiff(names(group_counts), control_name), collapse = "; "),
             n_samples = nrow(metadata_i),
             n_groups = nlevels(metadata_i$antcon),
             samples_per_group = paste(names(group_counts), as.integer(group_counts), sep = "=", collapse = "; "),
             permanova_Df = permanova_i$Df[1],
             permanova_F = permanova_i$F[1],
             permanova_R2 = permanova_i$R2[1],
             permanova_p = permanova_i$`Pr(>F)`[1],
             permdisp_F = permdisp_i$tab[1, "F"],
             permdisp_p = permdisp_i$tab[1, "Pr(>F)"])
})

write.csv(global_results, "community_composition_global_PERMANOVA_PERMDISP.csv", row.names = FALSE)

# ============================================================
# 12. Bray-Curtis dissimilarity to untreated controls
# ============================================================

calc_cross_bc_vs_control <- function(df, control_name) {
  
  df %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::group_modify(~ {
      
      wide_df <- .x %>%
        dplyr::select(sample_id, antcon, rep, name, abundance_rel) %>%
        tidyr::pivot_wider(names_from = name, values_from = abundance_rel, values_fill = 0)
      
      metadata <- wide_df %>% dplyr::select(sample_id, antcon, rep)
      
      community <- wide_df %>% dplyr::select(-sample_id, -antcon, -rep) %>% as.data.frame()
      
      rownames(community) <- metadata$sample_id
      
      control_ids <- metadata %>% dplyr::filter(antcon == control_name) %>% dplyr::pull(sample_id)
      
      treatment_groups <- setdiff(unique(as.character(metadata$antcon)), control_name)
      
      if (length(control_ids) != 3) warning("Expected three control replicates.")
      
      if (length(control_ids) == 0 || length(treatment_groups) == 0) return(tibble::tibble(antcon = character(), treatment_rep = metadata$rep[0], control_rep = metadata$rep[0], treatment_sample = character(), control_sample = character(), bray_curtis = numeric()))
      
      bray_matrix <- as.matrix(vegan::vegdist(community, method = "bray"))
      
      purrr::map_dfr(treatment_groups, function(treatment_i) {
        
        treatment_ids <- metadata %>% dplyr::filter(antcon == treatment_i) %>% dplyr::pull(sample_id)
        
        tidyr::expand_grid(treatment_sample = treatment_ids, control_sample = control_ids) %>%
          dplyr::mutate(antcon = treatment_i, treatment_rep = metadata$rep[match(treatment_sample, metadata$sample_id)], control_rep = metadata$rep[match(control_sample, metadata$sample_id)], bray_curtis = purrr::map2_dbl(treatment_sample, control_sample, ~ bray_matrix[.x, .y])) %>%
          dplyr::select(antcon, treatment_rep, control_rep, treatment_sample, control_sample, bray_curtis)
      })
    }) %>%
    dplyr::ungroup()
}

df_bc <- calc_cross_bc_vs_control(df_rep, control_name) %>%
  dplyr::mutate(carbon = factor(carbon, levels = c("LB", "M9CA")), antcon = factor(antcon, levels = antibiotics), time = factor(time, levels = c(5, 6, 8)))

distance_count <- df_bc %>% dplyr::count(carbon, time, antcon, name = "n_cross_distances")

if (any(distance_count$n_cross_distances != 9)) {
  warning("At least one treatment/time combination does not contain nine cross-group distances.")
}

df_bc_mean <- df_bc %>%
  dplyr::group_by(carbon, antcon, time) %>%
  dplyr::summarise(bray_curtis_mean = mean(bray_curtis, na.rm = TRUE), .groups = "drop")

p_bc <- ggplot() +
  geom_point(data = df_bc, aes(x = time, y = bray_curtis, color = antcon), position = position_jitter(width = 0.08, height = 0, seed = 123), size = 2, shape = 16) +
  geom_line(data = df_bc_mean, aes(x = time, y = bray_curtis_mean, color = antcon, group = antcon), linewidth = 1) +
  facet_wrap(~ carbon, ncol = 2) +
  scale_color_manual(values = color_map, breaks = antibiotics, drop = FALSE) +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = "Time (h)", y = "Bray-Curtis dissimilarity to untreated controls", color = "Antibiotic + Conc.") +
  theme_common

ggsave("BrayCurtis_9_cross_distances_vs_control.pdf", plot = p_bc, width = 9, height = 4.5)

# ============================================================
# 17. Bray-Curtis dissimilarity within untreated controls
# ============================================================

df_rel <- plot_df2 %>%
  dplyr::filter(time != 0, time != 10) %>%
  dplyr::group_by(carbon, tem, antcon, time, rep) %>%
  dplyr::mutate(abundance_rel = abundance_cal / sum(abundance_cal, na.rm = TRUE)) %>%
  dplyr::ungroup()

df_control <- df_rel %>% dplyr::filter(antcon == control_name, time != 4)

calc_within_control_bc <- function(df) {
  
  df %>%
    dplyr::group_by(carbon, time) %>%
    dplyr::group_modify(~ {
      
      df_sub <- .x %>%
        dplyr::group_by(rep, name) %>%
        dplyr::summarise(abundance = mean(abundance_rel, na.rm = TRUE), .groups = "drop")
      
      mat <- df_sub %>%
        tidyr::pivot_wider(names_from = name, values_from = abundance, values_fill = 0) %>%
        as.data.frame()
      
      rownames(mat) <- mat$rep
      mat$rep <- NULL
      
      if (nrow(mat) < 2) return(tibble::tibble(rep1 = character(), rep2 = character(), pair = character(), bray_curtis = numeric()))
      
      bc_mat <- as.matrix(vegan::vegdist(mat, method = "bray"))
      
      pairs <- combn(rownames(bc_mat), 2, simplify = FALSE)
      
      purrr::map_dfr(pairs, function(x) {
        data.frame(rep1 = x[1], rep2 = x[2], pair = paste(x[1], "vs", x[2]), bray_curtis = bc_mat[x[1], x[2]])
      })
    }) %>%
    dplyr::ungroup()
}

df_control_bc <- calc_within_control_bc(df_control)

pair_colors <- c("1 vs 2" = "#0072B2", "1 vs 3" = "#009E73", "2 vs 3" = "#D55E00")

p_control_bc <- ggplot(df_control_bc, aes(x = factor(time), y = bray_curtis, color = pair, group = pair)) +
  geom_point(position = position_jitter(width = 0.08, height = 0), size = 2.8, alpha = 0.9) +
  geom_line(linewidth = 0.8, alpha = 0.7) +
  scale_color_manual(values = pair_colors) +
  facet_wrap(~ carbon, ncol = 2) +
  labs(x = "Time (h)", y = "Bray-Curtis distance between replicates", color = "Replicate pair") +
  theme_common +
  ylim(0, 0.4)

ggsave("BrayCurtis_within_replicate_control.pdf", plot = p_control_bc, width = 8, height = 4)

# ============================================================
# 24. Replicate-level growth rate variance
# ============================================================

variance_by_rep <- plot_df2 %>%
  dplyr::filter(time %in% c(5, 6, 8), is.finite(net_rate), is.finite(rate_cal)) %>%
  dplyr::group_by(date, carbon, time, antcon, rep) %>%
  dplyr::summarise(n_members = dplyr::n(), net_rate_var = if (dplyr::n() >= 2) var(net_rate) else NA_real_, rate_cal_var = if (dplyr::n() >= 2) var(rate_cal) else NA_real_, .groups = "drop")

variance_summary <- variance_by_rep %>%
  dplyr::group_by(carbon, time, antcon) %>%
  dplyr::summarise(n_reps_net_rate = sum(!is.na(net_rate_var)), net_rate_var_mean = mean(net_rate_var, na.rm = TRUE), net_rate_var_SD = sd(net_rate_var, na.rm = TRUE), n_reps_rate_cal = sum(!is.na(rate_cal_var)), rate_cal_var_mean = mean(rate_cal_var, na.rm = TRUE), rate_cal_var_SD = sd(rate_cal_var, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(time = factor(time, levels = c(5, 6, 8)), antcon = factor(antcon, levels = antcon_levels)) %>%
  dplyr::arrange(carbon, time, antcon)

# ============================================================
# 25. Net growth rate variance over time
# ============================================================

combined_var_df <- plot_df2 %>%
  dplyr::filter(time %in% c(5, 6, 8), antcon %in% antcon_levels, is.finite(rate_cal), is.finite(net_rate)) %>%
  dplyr::group_by(carbon, time, antcon, rep) %>%
  dplyr::summarise(net_var = var(net_rate), rate_var = var(rate_cal), .groups = "drop") %>%
  dplyr::mutate(time = factor(time, levels = c(5, 6, 8)), antcon = factor(antcon, levels = antcon_levels))

net_var_df <- combined_var_df %>% dplyr::select(carbon, time, antcon, rep, net_var)

rate_var_df <- combined_var_df %>% dplyr::select(carbon, time, antcon, rep, rate_var)

p_net_var <- ggplot(net_var_df, aes(x = time, y = net_var, color = antcon, group = antcon)) +
  geom_point(aes(group = interaction(antcon, rep)), position = position_jitter(width = 0.05, height = 0), shape = 16) +
  stat_summary(aes(group = antcon), fun = mean, geom = "line", linewidth = 1) +
  facet_wrap(~ carbon, ncol = 2) +
  scale_color_manual(values = color_map, drop = FALSE) +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = "Time (h)", y = "Var(net rate)", color = "Antibiotic + Conc.") +
  theme_common

ggsave("net_rate_variance_vs_Non_treated_dilu0_by_carbon.pdf", plot = p_net_var, width = 8, height = 4)

# ============================================================
# 26. Statistical comparison of net growth rate variance
# ============================================================

significance_label <- function(p) dplyr::case_when(is.na(p) ~ NA_character_, p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

test_variance_vs_control <- function(df, grouping_columns) {
  
  df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(grouping_columns))) %>%
    dplyr::group_modify(~ {
      
      dat <- .x
      
      treatments <- setdiff(unique(as.character(dat$antcon)), control_name)
      
      purrr::map_dfr(treatments, function(trt) {
        
        subdat <- dat %>% dplyr::filter(antcon %in% c(control_name, trt), is.finite(net_var))
        
        n1 <- sum(subdat$antcon == control_name)
        n2 <- sum(subdat$antcon == trt)
        
        p_value <- if (n1 >= 2 && n2 >= 2) tryCatch(stats::t.test(net_var ~ antcon, data = subdat)$p.value, error = function(e) NA_real_) else NA_real_
        
        tibble::tibble(comparison = paste(control_name, "vs", trt), p.value = p_value)
      })
    }) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(grouping_columns))) %>%
    dplyr::mutate(p.adj = p.adjust(p.value, method = "BH"), signif = significance_label(p.adj)) %>%
    dplyr::ungroup()
}

sig_test_by_time <- test_variance_vs_control(net_var_df, c("carbon", "time"))

write.csv(sig_test_by_time, "sig_test-net_rate_variance_vs_Non_treated_dilu0_by_carbon.csv", row.names = FALSE)





