## ====RStudio中设置当前源文件目录作为工作目录================
#install.packages("rstudioapi")  #首次使用必须安装rstudioapi包
library(rstudioapi)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
path <-getwd()#路径

# Clinical microbiome alpha diversity: Fig. 2B, Fig. 2C and Fig. S1
# Run from the directory containing the two input files.
# Required packages: dplyr, tidyr, readr, ggplot2, patchwork, purrr.
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)
library(purrr)
set.seed(123)

# 1. Load species abundance and antibiotic exposure metadata
beta_classes <- c("Beta_Lactam", "BLBLI", "Carbapenem",
                  "Early_Generation_Cephalosporin",
                  "Advanced_Generation_Cephalosporin", "Monobactam")
other_classes <- c("Aminoglycoside", "Anaerobic", "Fluoroquinolone",
                   "Lincosamide", "Macrolide", "Tetracycline")
df_species <- read_tsv("cdiff_bracken_merged_species_prokaryotes.tsv", show_col_types = FALSE)
sample_position <- read.csv("deidentified_biorepository_cohort_v7_10_26.csv",
                            colClasses = c(UID = "character")) %>%
  select(UID, all_of(c(beta_classes, other_classes)))
stopifnot(!anyNA(sample_position$UID), !anyDuplicated(sample_position$UID))

# Calculate one diversity observation per sample.
# Shannon uses natural logarithms; richness counts taxa with positive abundance.
diversity <- df_species %>%
  pivot_longer(cols = -c(taxonomy_id, species), names_to = "UID", values_to = "abundance") %>%
  group_by(UID) %>%
  summarise(shannon = {
    p <- abundance / sum(abundance, na.rm = TRUE)
    p <- p[p > 0]
    -sum(p * log(p))
  }, richness = sum(abundance > 0, na.rm = TRUE), .groups = "drop")
stopifnot(all(diversity$UID %in% sample_position$UID))

# Preserve the original exposure definitions and missing-value convention.
# CDI is not included in the original other_drug definition.
plot_df_species <- diversity %>%
  left_join(sample_position, by = "UID") %>%
  mutate(all_beta_lactam = rowSums(across(all_of(beta_classes)), na.rm = TRUE),
         other_drug = rowSums(across(all_of(other_classes)), na.rm = TRUE),
         beta_lactam_group = factor(if_else(all_beta_lactam == 0,
                                            "No beta-lactam", "Beta-lactam"),
                                    levels = c("No beta-lactam", "Beta-lactam")))
stopifnot(nrow(plot_df_species) == 157)
metrics <- c("shannon", "richness")
y_labels <- c(shannon = "Shannon index", richness = "Richness")

# 2. Fig. S1: Four antibiotic exposure groups (157 samples)
group_levels <- c(
  "No antibiotics",
  "Beta-lactam only",
  "Non-beta-lactam only",
  "Both"
)
group_labels <- c(
  "No antibiotics" = "No antibiotics",
  "Beta-lactam only" = "\u03b2-lactam only",
  "Non-beta-lactam only" = "Non-\u03b2-lactam only",
  "Both" = "Both"
)
group_colors <- c(
  "No antibiotics" = "#B3B3B3",
  "Beta-lactam only" =  "#E0C080",
  "Non-beta-lactam only" = "#E64B35", 
  "Both" = "#00A087"
)
# ============================================================
# Construct four mutually exclusive groups
#
# No antibiotics:
#   all_beta_lactam == 0 & other_drug == 0
#
# Beta-lactam only:
#   all_beta_lactam > 0 & other_drug == 0
#
# Non-beta-lactam only:
#   all_beta_lactam == 0 & other_drug > 0
#
# Both:
#   all_beta_lactam > 0 & other_drug > 0
# ============================================================
plot_df_species <- plot_df_species %>%
  mutate(
    all_beta_lactam = as.numeric(as.character(all_beta_lactam)),
    other_drug = as.numeric(as.character(other_drug))
  )
plot_df_4groups <- plot_df_species %>%
  mutate(
    Antibiotic_Group = case_when(
      all_beta_lactam == 0 &
        other_drug == 0 ~
        "No antibiotics",
      all_beta_lactam > 0 &
        other_drug == 0 ~
        "Beta-lactam only",
      all_beta_lactam == 0 &
        other_drug > 0 ~
        "Non-beta-lactam only",
      all_beta_lactam > 0 &
        other_drug > 0 ~
        "Both",
      TRUE ~ NA_character_
    ),
    Antibiotic_Group = factor(
      Antibiotic_Group,
      levels = group_levels
    )
  ) %>%
  filter(
    !is.na(Antibiotic_Group)
  )
# ============================================================
# IMPORTANT:
# Diversity metrics should have one observation per UID.
# Prevent duplicated UID from being counted more than once.
# ============================================================
plot_df_4groups <- plot_df_4groups %>%
  distinct(
    UID,
    .keep_all = TRUE
  )
# ============================================================
# Check sample size
# ============================================================
group_sample_size <- plot_df_4groups %>%
  count(
    Antibiotic_Group,
    name = "n",
    .drop = FALSE
  )
print(group_sample_size)
stopifnot(identical(as.integer(group_sample_size$n), c(73L, 35L, 14L, 35L)))
# ============================================================
# Long format:
# one row = one UID × one diversity metric
# ============================================================
diversity_long_df <- plot_df_4groups %>%
  select(
    UID,
    Antibiotic_Group,
    all_of(metrics)
  ) %>%
  pivot_longer(
    cols = all_of(metrics),
    names_to = "Metric",
    values_to = "Diversity_Value"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = metrics
    ),
    Antibiotic_Group = factor(
      Antibiotic_Group,
      levels = group_levels
    )
  ) %>%
  filter(
    !is.na(Diversity_Value)
  )
# ============================================================
# Summary statistics
# n, mean, SD, median, IQR
# ============================================================
summary_stats <- diversity_long_df %>%
  group_by(
    Metric,
    Antibiotic_Group
  ) %>%
  summarise(
    n = n(),
    mean = mean(
      Diversity_Value,
      na.rm = TRUE
    ),
    sd = sd(
      Diversity_Value,
      na.rm = TRUE
    ),
    median = median(
      Diversity_Value,
      na.rm = TRUE
    ),
    IQR = IQR(
      Diversity_Value,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    across(
      c(
        mean,
        sd,
        median,
        IQR
      ),
      ~ round(.x, 4)
    )
  )
print(
  summary_stats,
  n = Inf
)

# ============================================================
# Six pairwise comparisons
#
# Wilcoxon rank-sum test; BH correction separately within each Metric
# ============================================================
pairwise_comparisons <- combn(group_levels, 2, simplify = FALSE)
wilcox_results <- map_dfr(unique(diversity_long_df$Metric), function(metric_i) {
  metric_df <- diversity_long_df %>% filter(Metric == metric_i)
  map_dfr(pairwise_comparisons, function(comparison_i) {
    group1_i <- comparison_i[1]
    group2_i <- comparison_i[2]
    group1_values <- metric_df %>% filter(Antibiotic_Group == group1_i) %>% pull(Diversity_Value)
    group2_values <- metric_df %>% filter(Antibiotic_Group == group2_i) %>% pull(Diversity_Value)
    p_value <- if (length(group1_values) > 0 && length(group2_values) > 0) wilcox.test(group1_values, group2_values, exact = FALSE)$p.value else NA_real_
    data.frame(Metric = as.character(metric_i), Group1 = group1_i, Group2 = group2_i, n_group1 = length(group1_values), mean_group1 = mean(group1_values), sd_group1 = sd(group1_values), median_group1 = median(group1_values), IQR_group1 = IQR(group1_values), n_group2 = length(group2_values), mean_group2 = mean(group2_values), sd_group2 = sd(group2_values), median_group2 = median(group2_values), IQR_group2 = IQR(group2_values), mean_difference_group2_minus_group1 = mean(group2_values) - mean(group1_values), median_difference_group2_minus_group1 = median(group2_values) - median(group1_values), p_value = p_value)
  })
}) %>% group_by(Metric) %>% mutate(p_adj_BH = p.adjust(p_value, method = "BH"), significance = case_when(is.na(p_adj_BH) ~ NA_character_, p_adj_BH < 0.0001 ~ "****", p_adj_BH < 0.001 ~ "***", p_adj_BH < 0.01 ~ "**", p_adj_BH < 0.05 ~ "*", TRUE ~ "ns"), higher_group = case_when(mean_group1 > mean_group2 ~ Group1, mean_group2 > mean_group1 ~ Group2, TRUE ~ "Equal")) %>% ungroup() %>% mutate(across(c(mean_group1, sd_group1, median_group1, IQR_group1, mean_group2, sd_group2, median_group2, IQR_group2, mean_difference_group2_minus_group1, median_difference_group2_minus_group1), ~ round(.x, 4)))
print(wilcox_results, n = Inf)
write.csv(wilcox_results, "diversity_species_4groups_pairwise_wilcox_BH.csv", row.names = FALSE)
plot_list <- list()
for (metric in metrics) {
  # ----------------------------------------------------------
  # Data for one metric
  # ----------------------------------------------------------
  metric_df <- diversity_long_df %>%
    filter(
      Metric == metric
    )
  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------
  p <- ggplot(
    metric_df,
    aes(
      x = Antibiotic_Group,
      y = Diversity_Value,
      fill = Antibiotic_Group
    )
  ) +
    geom_boxplot(
      width = 0.60,
      alpha = 0.65,
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.15,
      height = 0,
      alpha = 0.50,
      size = 1.5,
      color = "black"
    ) +
    scale_fill_manual(
      values = group_colors,
      breaks = group_levels,
      drop = FALSE
    ) +
    scale_x_discrete(
      breaks = group_levels,
      labels = group_labels,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(
          0.02,
          0.08
        )
      )
    ) +
    coord_cartesian(
      ylim = c(
        0,
        NA
      ),
      clip = "off"
    ) +
    labs(
      x = NULL,
      y = y_labels[[metric]],
      title = NULL
    ) +
    theme_bw(
      base_size = 16
    ) +
    theme(
      axis.text.x = element_text(
        size = 11,
        angle = 30,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(
        size = 14
      ),
      axis.title.y = element_text(
        size = 14
      ),
      plot.title = element_blank(),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(
        10,
        20,
        10,
        10
      )
    )
  plot_list[[metric]] <- p
}
# ============================================================
# Combine two panels
# ============================================================
final_plot <- (
  plot_list$shannon +
    plot_list$richness
) +
  plot_layout(
    nrow = 1
  )
# ============================================================
# Save PDF
# ============================================================
ggsave(
  filename =
    "diversity_species_4_antibiotic_groups.pdf",
  plot =
    final_plot,
  width = 12,
  height = 4,
  units = "in"
)

# 3. Fig. 2C: Five beta-lactam subclasses and control
all_beta_lactam_list_1 <- c(
  "Advanced_Generation_Cephalosporin",
  "Beta_Lactam",
  "BLBLI",
  "Carbapenem",
  "Early_Generation_Cephalosporin" )

group_levels <- c(
  "Control",
  all_beta_lactam_list_1 )

group_labels <- c(
  Control = "Control",
  Advanced_Generation_Cephalosporin = "Advanced-generation\ncephalosporin",
  Beta_Lactam = "Beta-lactam",
  BLBLI = "BL/BLI",
  Carbapenem = "Carbapenem",
  Early_Generation_Cephalosporin = "Early-generation\ncephalosporin"
)

group_colors <- c(
  Control = "#B3B3B3",
  Advanced_Generation_Cephalosporin = "#E64B35",
  Beta_Lactam = "#4DBBD5",
  BLBLI = "#00A087",
  Carbapenem = "#F39B7F",
  Early_Generation_Cephalosporin = "#3C5488"
)
# ============================================================
# Construct six plotting groups
# ============================================================

# Control:
# all_beta_lactam == 0 and other_drug == 0
control_df <- plot_df_species %>%
  filter(
    all_beta_lactam == 0,
    other_drug == 0
  ) %>%
  mutate(Drug_Class = "Control")  ##73 UIDs

# Five beta-lactam exposure groups:
# corresponding drug-class dose > 0 and other_drug == 0
treatment_df <- plot_df_species %>%
  filter(other_drug == 0) %>%
  pivot_longer(
    cols = all_of(all_beta_lactam_list_1),
    names_to = "Drug_Class",
    values_to = "Dose"
  ) %>%
  filter(!is.na(Dose), Dose > 0) %>%
  select(-Dose)

plot_df_6groups <- bind_rows(
  control_df,
  treatment_df
) %>%
  mutate(
    Drug_Class = factor(
      Drug_Class,
      levels = group_levels
    )
  )

# Check sample size for each group
group_sample_size <- plot_df_6groups %>%
  count(Drug_Class, name = "n")

print(group_sample_size)

# ============================================================
# Long format for diversity metrics
# ============================================================

diversity_long_df <- plot_df_6groups %>%
  pivot_longer(
    cols = all_of(metrics),
    names_to = "Metric",
    values_to = "Diversity_Value"
  ) %>%
  mutate(
    Metric = factor(Metric, levels = metrics),
    Drug_Class = factor(Drug_Class, levels = group_levels)
  ) %>%
  filter(!is.na(Diversity_Value))
stat_results <- map_dfr(
  unique(diversity_long_df$Metric),
  
  function(metric_i) {
    
    # Data for one diversity metric
    metric_df <- diversity_long_df %>%
      filter(
        Metric == metric_i,
        !is.na(Diversity_Value)
      )
    
    # --------------------------------------------------------
    # Compare Control with each beta-lactam class
    # --------------------------------------------------------
    
    map_dfr(
      all_beta_lactam_list_1,
      
      function(treatment_i) {
        
        # Keep only Control + current treatment
        test_df <- metric_df %>%
          filter(
            Drug_Class %in% c(
              "Control",
              treatment_i
            )
          )
        
        # ----------------------------------------------------
        # Extract Control
        # ----------------------------------------------------
        
        control_values <- test_df %>%
          filter(
            Drug_Class == "Control"
          ) %>%
          pull(Diversity_Value)
        
        # ----------------------------------------------------
        # Extract current beta-lactam class
        # ----------------------------------------------------
        
        treatment_values <- test_df %>%
          filter(
            Drug_Class == treatment_i
          ) %>%
          pull(Diversity_Value)
        
        
        # ----------------------------------------------------
        # Wilcoxon rank-sum test
        # ----------------------------------------------------
        
        if (
          length(control_values) > 0 &&
          length(treatment_values) > 0
        ) {
          
          test <- wilcox.test(
            treatment_values,
            control_values,
            exact = FALSE
          )
          
          p_value <- test$p.value
          
        } else {
          
          p_value <- NA_real_
        }
        
        
        # ----------------------------------------------------
        # Output one row per comparison
        # ----------------------------------------------------
        
        data.frame(
          
          Metric = metric_i,
          
          Control_group = "Control",
          
          Treatment_group = treatment_i,
          
          
          # ----------------------
          # Control summary
          # ----------------------
          
          n_control =
            length(control_values),
          
          mean_control =
            mean(
              control_values,
              na.rm = TRUE
            ),
          
          sd_control =
            sd(
              control_values,
              na.rm = TRUE
            ),
          
          median_control =
            median(
              control_values,
              na.rm = TRUE
            ),
          
          IQR_control =
            IQR(
              control_values,
              na.rm = TRUE
            ),
          
          
          # ----------------------
          # Treatment summary
          # ----------------------
          
          n_treatment =
            length(treatment_values),
          
          mean_treatment =
            mean(
              treatment_values,
              na.rm = TRUE
            ),
          
          sd_treatment =
            sd(
              treatment_values,
              na.rm = TRUE
            ),
          
          median_treatment =
            median(
              treatment_values,
              na.rm = TRUE
            ),
          
          IQR_treatment =
            IQR(
              treatment_values,
              na.rm = TRUE
            ),
          
          
          # ----------------------
          # Effect estimate
          # Treatment - Control
          # ----------------------
          
          mean_difference =
            mean(
              treatment_values,
              na.rm = TRUE
            ) -
            mean(
              control_values,
              na.rm = TRUE
            ),
          
          median_difference =
            median(
              treatment_values,
              na.rm = TRUE
            ) -
            median(
              control_values,
              na.rm = TRUE
            ),
          
          
          # ----------------------
          # Wilcoxon P
          # ----------------------
          
          p_value = p_value
        )
      }
    )
  }
)


# ============================================================
# BH correction
#
# IMPORTANT:
# This preserves your original grouping:
# BH adjustment is done separately within each Metric
# ============================================================

stat_results <- stat_results %>%
  
  group_by(Metric) %>%
  
  mutate(
    
    p_adj_BH = p.adjust(
      p_value,
      method = "BH"
    ),
    
    significance = case_when(
      
      is.na(p_adj_BH) ~ NA_character_,
      
      p_adj_BH < 0.0001 ~ "****",
      
      p_adj_BH < 0.001 ~ "***",
      
      p_adj_BH < 0.01 ~ "**",
      
      p_adj_BH < 0.05 ~ "*",
      
      TRUE ~ "ns"
    ),
    
    # Which group has higher mean?
    higher_group = case_when(
      
      mean_treatment > mean_control ~
        "Treatment",
      
      mean_treatment < mean_control ~
        "Control",
      
      TRUE ~ "Equal"
    )
  ) %>%
  
  ungroup()


# ============================================================
# Optional: round numerical summary columns
# ============================================================

stat_results <- stat_results %>%
  
  mutate(
    
    across(
      c(
        mean_control,
        sd_control,
        median_control,
        IQR_control,
        mean_treatment,
        sd_treatment,
        median_treatment,
        IQR_treatment,
        mean_difference,
        median_difference
      ),
      ~ round(.x, 4)
    )
  )


# ============================================================
# Print
# ============================================================

print(
  stat_results,
  n = Inf
)


# ============================================================
# Save
# ============================================================

write.csv(
  stat_results,
  file =
    "diversity_species_by_six_beta_lactam_groups_wilcox_108.csv",
  row.names = FALSE
)

plot_list <- list()
for (metric in metrics) {
  
  metric_df <- diversity_long_df %>%
    filter(Metric == metric)
  
  p <- ggplot(
    metric_df,
    aes(
      x = Drug_Class,
      y = Diversity_Value,
      fill = Drug_Class
    )
  ) +
    geom_boxplot(
      width = 0.60,
      alpha = 0.65,
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.15,
      height = 0,
      alpha = 0.50,
      size = 1.5,
      color = "black"
    ) +
    scale_fill_manual(
      values = group_colors,
      breaks = group_levels,
      labels = group_labels,
      drop = FALSE
    ) +
    scale_x_discrete(
      breaks = group_levels,
      labels = group_labels,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.02, 0.25))
    ) +
    coord_cartesian(ylim = c(0, NA), clip = "off") +
    labs(
      x = NULL,
      y = y_labels[[metric]],
      fill = "Group"
    ) +
    theme_bw(base_size = 16) +
    theme(
      axis.text.x = element_text(
        size = 11,
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(10, 20, 10, 10)
    )
  
  plot_list[[metric]] <- p
}

final_plot <- (
  plot_list$shannon +
    plot_list$richness
) +
  plot_layout(nrow = 1)

ggsave(filename = "diversity_species_by_six_beta_lactam_groups_108.pdf", plot = final_plot,
       width = 12, height = 4, units = "in")

# 4. Fig. 2B: Beta-lactam exposure after excluding other antibiotics
plot_df_species_remove_other_drug <- plot_df_species %>% filter(other_drug == 0)
stopifnot(nrow(plot_df_species_remove_other_drug) == 108)
print(count(plot_df_species_remove_other_drug, beta_lactam_group))
plot_list <- list()
for (metric in metrics) {
  p <- ggplot( plot_df_species_remove_other_drug,  aes(
    x = beta_lactam_group,
    y = .data[[metric]],
    fill = beta_lactam_group ) ) +
    
    # Boxplot
    geom_boxplot( width = 0.6,alpha = 0.6, outlier.shape = NA ) +
    ylim (0, NA)+
    # Individual UID points
    geom_jitter(
      width = 0.15,
      height = 0,
      alpha = 0.5,
      size = 1.5,
      color = "black" ) +
    scale_fill_manual( values = c( "No beta-lactam" = "#999999", "Beta-lactam" = "#E0C080" ) ) +  #   "#0072B2"
    scale_color_manual( values = c( "No beta-lactam" = "#666666", "Beta-lactam" = "#E0C080" ), guide = "none" ) +
    labs( x = NULL, y = y_labels[[metric]]  ) +
    theme_bw(base_size = 16) +
    theme(axis.text.x = element_text( size = 14, angle = 45,  hjust = 1  ),
          axis.text.y = element_text(size = 16),
          axis.title.x = element_text(size = 18),
          axis.title.y = element_text(size = 18),
          legend.position = "none",
          panel.grid = element_blank() )
  
  plot_list[[metric]] <- p
}

# ============================================================
# 4. Combine two panels into one row
# ============================================================
final_plot <- (
  plot_list$shannon +
    plot_list$richness) +
  plot_layout(nrow = 1, guides = "collect") & theme( legend.position = "none")
ggsave( filename = "diversity_species_if_beta_lactam_remove_other_drug_108.pdf",plot = final_plot, width = 9, height = 4, units = "in")


stat_results <- data.frame()
for (metric in metrics) {
  # Remove NA
  test_df <- plot_df_species_remove_other_drug %>%
    select(beta_lactam_group, value = all_of(metric)) %>%
    filter(!is.na(value))
  # Wilcoxon test
  test <- wilcox.test(
    value ~ beta_lactam_group,
    data = test_df,
    exact = FALSE )
  
  # Group summary
  summary_df <- test_df %>% group_by(beta_lactam_group) %>%
    summarise(
      n = n(),
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      IQR = IQR(value, na.rm = TRUE),
      .groups = "drop" )
  
  # Extract summary values
  control <- summary_df %>% filter(beta_lactam_group == "No beta-lactam")
  treated <- summary_df %>% filter(beta_lactam_group == "Beta-lactam")
  
  # Add results
  stat_results <- bind_rows(stat_results, data.frame(
    metric = metric,
    n_control = control$n,
    mean_control = control$mean,
    sd_control = control$sd,
    median_control = control$median,
    IQR_control = control$IQR,
    
    n_beta_lactam = treated$n,
    mean_beta_lactam = treated$mean,
    sd_beta_lactam = treated$sd,
    median_beta_lactam = treated$median,
    IQR_beta_lactam = treated$IQR,
    
    p_value = test$p.value )
  )
}

stat_results <- stat_results %>% mutate(p_adj_BH = p.adjust(
  p_value,
  method = "BH" ),
  significance = case_when(
    p_adj_BH < 0.001 ~ "***",
    p_adj_BH < 0.01  ~ "**",
    p_adj_BH < 0.05  ~ "*",
    TRUE ~ "ns"  ) )
write.csv(stat_results, "diversity_species_if_beta_lactam_remove_other_drug_Wilcoxon_108.csv",row.names = FALSE)

