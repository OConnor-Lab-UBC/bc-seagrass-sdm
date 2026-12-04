###############################################################################
#
# Authors:      Ashley Park
# Affiliation:  Fisheries and Oceans Canada (DFO) and University of British Columbia
# Contact:      e-mail: ashley.park@dfo-mpo.gc.ca 
# Project:      BC Seagrass SDM
##
# Objective:
# ---------
# rank all models to find best model
# create plot of all metrics in on 0-1
###############################################################################
# AUC, Tjur, Specificity, Sensitivity range 0-1 with higher values better
# Brier ranges 0-1 with low values better
# Logloss ranges 0- infinity with low values better and values >1 very poor or highly overconfident incorrect predictions (will cap 0-1)
# TSS ranges from -1 to 1 but values <0 are worse than random so can cap it at 0-1


library(dplyr)
library(fmsb)
library(pheatmap)
library(RColorBrewer)
library(ggplotify)
library(cowplot)
library(patchwork)
library(grid)
library(tidyr)
library(ggplot2)
library(tibble)
library(tidyverse)
library(ggh4x)


# # ---------- Percentile rank functions ----------
# # Higher = better
pr_pos <- function(x) {
  (rank(x, ties.method = "average") - 1) / (sum(!is.na(x)) - 1)
}

pr_neg <- function(x) {
  (rank(-x, ties.method = "average") - 1) / (sum(!is.na(x)) - 1)
}

my_cols <- colorRampPalette(rev(brewer.pal(7, "RdYlBu")))(100)
breaks <- seq(0, 1, length.out = 101)

# # ---- Colors ----
# model_cols <- c(
#   "GLM_bccm" = "#66C2A5",
#   "GLMM_bccm" = "#FC8D62",
#   "GBM_bccm" = "#8DA0CB",
#   "XGBoost_bccm" = "#E78AC3",
#   "GLM_nep" = "#A6D854",
#   "GLMM_nep" = "#FFD92F",
#   "GBM_nep" = "#E5C494",
#   "XGBoost_nep" = "#B3B3B3"
# )

model_order <- c(
  "GLM_bccm", "GLMM_bccm", "GBM_bccm", "XGBoost_bccm",
  "GLM_nep", "GLMM_nep", "GBM_nep", "XGBoost_nep"
)

###eelgrass
load("code/output_data/model_results/final_metrics_eelgrass.RData")
load("code/output_data/model_results/final_metrics_eelgrass_fieldnointertidal.RData")

rank_table_eelgrass <- final_metrics_eelgrass %>%
  select(-threshold_spatial, -threshold_field, -threshold_temporal, -threshold_independent) %>%  # Exclude all columns with 'threshold' in their names
  rename(Model = model, 
         AUC_Spatial = auc_spatial,
         Tjur_Spatial = tjur_spatial,
         Brier_Spatial = brier_spatial,
         Logloss_Spatial = logloss_spatial,
         Sensitivity_Spatial = sensitivity_spatial,
         Specificity_Spatial = specificity_spatial,
         TSS_Spatial = tss_spatial,
         AUC_Temporal = auc_temporal,
         Tjur_Temporal = tjur_temporal,
         Brier_Temporal = brier_temporal,
         Logloss_Temporal = logloss_temporal,
         Sensitivity_Temporal = sensitivity_temporal,
         Specificity_Temporal = specificity_temporal,
         TSS_Temporal = tss_temporal,
         AUC_Independent = auc_independent,
         Tjur_Independent = tjur_independent,
         Brier_Independent = brier_independent,
         Logloss_Independent = logloss_independent,
         Sensitivity_Independent = sensitivity_independent,
         Specificity_Independent = specificity_independent,
         TSS_Independent = tss_independent,
         AUC_Targeted = auc_field,
         Tjur_Targeted = tjur_field,
         Brier_Targeted = brier_field,
         Logloss_Targeted = logloss_field,
         Sensitivity_Targeted = sensitivity_field,
         Specificity_Targeted = specificity_field,
         TSS_Targeted = tss_field) 

#maybe better to have as percentile ranks to compare more broadly across whole grid
rank_table_pr_eelgrass <- rank_table_eelgrass %>%
  mutate(
    
    # Spatial
    Spatial_AUC = pr_pos(AUC_Spatial),
    Spatial_Tjur = pr_pos(Tjur_Spatial),
    Spatial_Brier = pr_neg(Brier_Spatial),
    Spatial_Logloss = pr_neg(Logloss_Spatial),
    Spatial_Sensitivity = pr_pos(Sensitivity_Spatial),
    Spatial_Specificity = pr_pos(Specificity_Spatial),
    Spatial_TSS = pr_pos(TSS_Spatial),
    
    # Temporal
    Temporal_AUC = pr_pos(AUC_Temporal),
    Temporal_Tjur = pr_pos(Tjur_Temporal),
    Temporal_Brier = pr_neg(Brier_Temporal),
    Temporal_Logloss = pr_neg(Logloss_Temporal),
    Temporal_Sensitivity = pr_pos(Sensitivity_Temporal),
    Temporal_Specificity = pr_pos(Specificity_Temporal),
    Temporal_TSS = pr_pos(TSS_Temporal),
    
    # Independent
    Independent_AUC = pr_pos(AUC_Independent),
    Independent_Tjur = pr_pos(Tjur_Independent),
    Independent_Brier = pr_neg(Brier_Independent),
    Independent_Logloss = pr_neg(Logloss_Independent),
    Independent_Sensitivity = pr_pos(Sensitivity_Independent),
    Independent_Specificity = pr_pos(Specificity_Independent),
    Independent_TSS = pr_pos(TSS_Independent),
    
    # Targeted
    Targeted_AUC = pr_pos(AUC_Targeted),
    Targeted_Tjur = pr_pos(Tjur_Targeted),
    Targeted_Brier = pr_neg(Brier_Targeted),
    Targeted_Logloss = pr_neg(Logloss_Targeted),
    Targeted_Sensitivity = pr_pos(Sensitivity_Targeted),
    Targeted_Specificity = pr_pos(Specificity_Targeted),
    Targeted_TSS = pr_pos(TSS_Targeted)
  )

rank_table_pr_eelgrass <- rank_table_pr_eelgrass %>%
  mutate(
    Spatial = rowMeans(
      select(
        .,
        Spatial_AUC,
        Spatial_TSS,
        Spatial_Logloss
      ),
      na.rm = TRUE
    ),
    
    Temporal = rowMeans(
      select(
        .,
        Temporal_AUC,
        Temporal_TSS,
        Temporal_Logloss
      ),
      na.rm = TRUE
    ),
    
    Independent = rowMeans(
      select(
        .,
        Independent_AUC,
        Independent_TSS,
        Independent_Logloss
      ),
      na.rm = TRUE
    ),
    
    Targeted = rowMeans(
      select(
        .,
        Targeted_AUC,
        Targeted_TSS,
        Targeted_Logloss
      ),
      na.rm = TRUE
    ),
    
    FinalScore = rowMeans(
      select(
        .,
        Spatial_AUC, Spatial_TSS, Spatial_Logloss,
        Temporal_AUC, Temporal_TSS, Temporal_Logloss,
        Independent_AUC, Independent_TSS, Independent_Logloss,
        Targeted_AUC, Targeted_TSS, Targeted_Logloss
      ),
      na.rm = TRUE
    )
  )


plot_df_eelgrass <- rank_table_eelgrass %>%
  select(-matches("_sd_")) %>%
  pivot_longer(
    cols = -Model,
    names_to = c("Metric", "Validation"),
    names_pattern = "(.+)_(Spatial|Temporal|Independent|Targeted)",
    values_to = "Value"
  )

plot_sd_eelgrass <- rank_table_eelgrass %>%
  select(Model, matches("_sd_")) %>%
  pivot_longer(
    cols = -Model,
    names_to = c("Metric", "Validation"),
    names_pattern = "^(.*)_sd_(.*)$",
    values_to = "SD"
  ) %>%
  mutate(
    Metric = str_to_title(Metric),
    Metric = recode(
      Metric,
      Auc = "AUC",
      Tss = "TSS",
      Tjur = "Tjur",
      Logloss = "Logloss"
    ),
    Validation = str_to_title(Validation)
  )

# combine means + SD
plot_df_eelgrass <- plot_df_eelgrass %>%
  left_join(
    plot_sd_eelgrass,
    by = c("Model", "Metric", "Validation")
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "Tjur",
        "Sensitivity",
        "Specificity",
        "TSS",
        "Logloss",
        "Brier"
      )
    ),
    
    Validation = factor(
      Validation,
      levels = c(
        "Spatial",
        "Temporal",
        "Independent",
        "Targeted"
      )
    ),
    
    Model = factor(
      Model,
      levels = model_order
    )
  )


###surfgrass
load("code/output_data/model_results/final_metrics_surfgrass.RData")
load("code/output_data/model_results/final_metrics_surfgrass_fieldnointertidal.RData")

rank_table_surfgrass <- final_metrics_surfgrass %>%
  select(-threshold_spatial, -threshold_field, -threshold_temporal, -threshold_independent) %>%  # Exclude all columns with 'threshold' in their names
  rename(Model = model, 
         AUC_Spatial = auc_spatial,
         Tjur_Spatial = tjur_spatial,
         Brier_Spatial = brier_spatial,
         Logloss_Spatial = logloss_spatial,
         Sensitivity_Spatial = sensitivity_spatial,
         Specificity_Spatial = specificity_spatial,
         TSS_Spatial = tss_spatial,
         AUC_Temporal = auc_temporal,
         Tjur_Temporal = tjur_temporal,
         Brier_Temporal = brier_temporal,
         Logloss_Temporal = logloss_temporal,
         Sensitivity_Temporal = sensitivity_temporal,
         Specificity_Temporal = specificity_temporal,
         TSS_Temporal = tss_temporal,
         AUC_Independent = auc_independent,
         Tjur_Independent = tjur_independent,
         Brier_Independent = brier_independent,
         Logloss_Independent = logloss_independent,
         Sensitivity_Independent = sensitivity_independent,
         Specificity_Independent = specificity_independent,
         TSS_Independent = tss_independent,
         AUC_Targeted = auc_field,
         Tjur_Targeted = tjur_field,
         Brier_Targeted = brier_field,
         Logloss_Targeted = logloss_field,
         Sensitivity_Targeted = sensitivity_field,
         Specificity_Targeted = specificity_field,
         TSS_Targeted = tss_field) 

#maybe better to have as percentile ranks to compare more broadly across whole grid
rank_table_pr_surfgrass <- rank_table_surfgrass %>%
  mutate(
    
    # Spatial
    Spatial_AUC = pr_pos(AUC_Spatial),
    Spatial_Tjur = pr_pos(Tjur_Spatial),
    Spatial_Brier = pr_neg(Brier_Spatial),
    Spatial_Logloss = pr_neg(Logloss_Spatial),
    Spatial_Sensitivity = pr_pos(Sensitivity_Spatial),
    Spatial_Specificity = pr_pos(Specificity_Spatial),
    Spatial_TSS = pr_pos(TSS_Spatial),
    
    # Temporal
    Temporal_AUC = pr_pos(AUC_Temporal),
    Temporal_Tjur = pr_pos(Tjur_Temporal),
    Temporal_Brier = pr_neg(Brier_Temporal),
    Temporal_Logloss = pr_neg(Logloss_Temporal),
    Temporal_Sensitivity = pr_pos(Sensitivity_Temporal),
    Temporal_Specificity = pr_pos(Specificity_Temporal),
    Temporal_TSS = pr_pos(TSS_Temporal),
    
    # Independent
    Independent_AUC = pr_pos(AUC_Independent),
    Independent_Tjur = pr_pos(Tjur_Independent),
    Independent_Brier = pr_neg(Brier_Independent),
    Independent_Logloss = pr_neg(Logloss_Independent),
    Independent_Sensitivity = pr_pos(Sensitivity_Independent),
    Independent_Specificity = pr_pos(Specificity_Independent),
    Independent_TSS = pr_pos(TSS_Independent),
    
    # Targeted
    Targeted_AUC = pr_pos(AUC_Targeted),
    Targeted_Tjur = pr_pos(Tjur_Targeted),
    Targeted_Brier = pr_neg(Brier_Targeted),
    Targeted_Logloss = pr_neg(Logloss_Targeted),
    Targeted_Sensitivity = pr_pos(Sensitivity_Targeted),
    Targeted_Specificity = pr_pos(Specificity_Targeted),
    Targeted_TSS = pr_pos(TSS_Targeted)
  )

rank_table_pr_surfgrass <- rank_table_pr_surfgrass %>%
  mutate(
    Spatial = rowMeans(
      select(
        .,
        Spatial_AUC,
        Spatial_TSS,
        Spatial_Logloss
      ),
      na.rm = TRUE
    ),
    
    Temporal = rowMeans(
      select(
        .,
        Temporal_AUC,
        Temporal_TSS,
        Temporal_Logloss
      ),
      na.rm = TRUE
    ),
    
    Independent = rowMeans(
      select(
        .,
        Independent_AUC,
        Independent_TSS,
        Independent_Logloss
      ),
      na.rm = TRUE
    ),
    
    Targeted = rowMeans(
      select(
        .,
        Targeted_AUC,
        Targeted_TSS,
        Targeted_Logloss
      ),
      na.rm = TRUE
    ),
    
    FinalScore = rowMeans(
      select(
        .,
        Spatial_AUC, Spatial_TSS, Spatial_Logloss,
        Temporal_AUC, Temporal_TSS, Temporal_Logloss,
        Independent_AUC, Independent_TSS, Independent_Logloss,
        Targeted_AUC, Targeted_TSS, Targeted_Logloss
      ),
      na.rm = TRUE
    )
  )



plot_df_surfgrass <- rank_table_surfgrass %>%
  select(-matches("_sd_")) %>%
  pivot_longer(
    cols = -Model,
    names_to = c("Metric", "Validation"),
    names_pattern = "(.+)_(Spatial|Temporal|Independent|Targeted)",
    values_to = "Value"
  )

plot_sd_surfgrass <- rank_table_surfgrass %>%
  select(Model, matches("_sd_")) %>%
  pivot_longer(
    cols = -Model,
    names_to = c("Metric", "Validation"),
    names_pattern = "^(.*)_sd_(.*)$",
    values_to = "SD"
  ) %>%
  mutate(
    Metric = str_to_title(Metric),
    Metric = recode(
      Metric,
      Auc = "AUC",
      Tss = "TSS",
      Tjur = "Tjur",
      Logloss = "Logloss"
    ),
    Validation = str_to_title(Validation)
  )

# combine means + SD
plot_df_surfgrass <- plot_df_surfgrass %>%
  left_join(
    plot_sd_surfgrass,
    by = c("Model", "Metric", "Validation")
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "Tjur",
        "Sensitivity",
        "Specificity",
        "TSS",
        "Logloss",
        "Brier"
      )
    ),
    
    Validation = factor(
      Validation,
      levels = c(
        "Spatial",
        "Temporal",
        "Independent",
        "Targeted"
      )
    ),
    
    Model = factor(
      Model,
      levels = model_order
    )
  )


###############################################################################
# COMBINED METRIC FIGURE
# - NEP models only
# - Remove Brier
# - 6 metric panels
# - Validation = colour
# - Species = shape
# - Model = y-axis
###############################################################################
plot_df_eelgrass <- plot_df_eelgrass %>%
  mutate(Species = "Eelgrass")

plot_df_surfgrass <- plot_df_surfgrass %>%
  mutate(Species = "Surfgrass")

#--------------------------------------------------
# Keep NEP models only
#--------------------------------------------------

keep_models <- c(
  "GLM_bccm",
  "GLMM_bccm",
  "GBM_bccm",
  "XGBoost_bccm",
  "GLM_nep",
  "GLMM_nep",
  "GBM_nep",
  "XGBoost_nep"
)


plot_df_all <- bind_rows(
  plot_df_eelgrass,
  plot_df_surfgrass
) %>%
  filter(
    Model %in% keep_models,
    Metric != "Brier"
  ) %>%
  mutate(
    xmin = pmax(Value - SD, 0),
    xmax = Value + SD
  )

plot_df_all <- plot_df_all %>%
  mutate(
    ModelFamily = case_when(
      grepl("^GLMM_", Model) ~ "GLMM",
      grepl("^GLM_", Model) ~ "GLM",
      grepl("^GBM_", Model) ~ "GBM",
      grepl("^XGBoost_", Model) ~ "XGBoost"
    ),
    
    Source = case_when(
      grepl("_bccm$", Model) ~ "BCCM",
      grepl("_nep$", Model) ~ "NEP"
    )
  )
#--------------------------------------------------
# Clean labels
#--------------------------------------------------

plot_df_all <- plot_df_all %>%
  mutate(
    
    ModelFamily = factor(
      ModelFamily,
      levels = c(
        "GLM",
        "GLMM",
        "GBM",
        "XGBoost"
      )
    ),
    
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "Tjur",
        "Sensitivity",
        "Specificity",
        "TSS",
        "Logloss"
      ),
      labels = c(
        "AUC",
        "Tjur R²",
        "Sensitivity",
        "Specificity",
        "TSS",
        "Log Loss"
      )
    ),
    
    Validation = factor(
      Validation,
      levels = c(
        "Spatial",
        "Temporal",
        "Independent",
        "Targeted"
      )
    ),
    
    Species = factor(
      Species,
      levels = c(
        "Eelgrass",
        "Surfgrass"
      )
    )
  )

#--------------------------------------------------
# Metric-specific adjustments
#--------------------------------------------------

# plot_df_all <- plot_df_all %>%
#   mutate(
#     xmin = pmax(Value - SD, 0),
#     xmax = Value + SD
#   )
plot_df_all <- plot_df_all %>%
  mutate(
    xmin = case_when(
      Metric %in% c("AUC", "Tjur", "Sensitivity", "Specificity") ~
        pmax(Value - SD, 0),
      Metric == "TSS" ~
        pmax(Value - SD, -1),
      TRUE ~
        Value - SD
    ),
    
    xmax = case_when(
      Metric %in% c("AUC", "Tjur", "Sensitivity", "Specificity") ~
        pmin(Value + SD, 1),
      Metric == "TSS" ~
        pmin(Value + SD, 1),
      TRUE ~
        Value + SD
    )
  )


plot_df_all <- plot_df_all %>%
  mutate(
    SpeciesSource = case_when(
      Species == "Eelgrass"  & Source == "NEP"  ~ "Eelgrass_NEP",
      Species == "Eelgrass"  & Source == "BCCM" ~ "Eelgrass_BCCM",
      Species == "Surfgrass" & Source == "NEP"  ~ "Surfgrass_NEP",
      Species == "Surfgrass" & Source == "BCCM" ~ "Surfgrass_BCCM"
    ),

    SpeciesSource = factor(
      SpeciesSource,
      levels = c(
        "Eelgrass_NEP",
        "Eelgrass_BCCM",
        "Surfgrass_NEP",
        "Surfgrass_BCCM"
      )
    )
  )

#--------------------------------------------------
# Colours
#--------------------------------------------------

validation_cols <- c(
  Spatial     = "#009E73",
  Temporal    = "#E69F00",
  Independent = "#0072B2",
  Targeted    = "#CC79A7"
)

#--------------------------------------------------
# Plot
#--------------------------------------------------



pd <- position_dodge(width = 0.45)

metric_plot <- ggplot(
  plot_df_all,
  aes(
    x = Value,
    y = ModelFamily,
    colour = Validation,
    shape = SpeciesSource,
    group = interaction(Validation, SpeciesSource)
  )
) +
  
  geom_errorbar(
    aes(
      xmin = xmin,
      xmax = xmax
    ),
    orientation = "y",
    width = 0,
    position = pd,
    linewidth = 0.5,
    alpha = 0.8
  ) +
  
  geom_point(
    position = pd,
    size = 2.8,
    stroke = 0.8
  ) +
  
  facet_wrap(
    ~ Metric,
    ncol = 2,
    scales = "free_x"
  ) +
  
  scale_shape_manual(
    values = c(
      Eelgrass_NEP  = 16, # filled circle
      Eelgrass_BCCM = 1,  # open circle
      Surfgrass_NEP = 17, # filled triangle
      Surfgrass_BCCM = 2  # open triangle
    ),
    labels = c(
      Eelgrass_NEP  = "Eelgrass (NEP)",
      Eelgrass_BCCM = "Eelgrass (BCCM)",
      Surfgrass_NEP = "Surfgrass (NEP)",
      Surfgrass_BCCM = "Surfgrass (BCCM)"
    )
  ) +
  
  scale_colour_manual(
    values = validation_cols
  ) +
  
  labs(
    x = "Metric value",
    y = NULL,
    colour = "Validation",
    shape = NULL
  ) +
  scale_x_continuous(
    labels = function(x) {
      ifelse(x == round(x), as.character(round(x)), sprintf("%.1f", x))
    }
  ) +
  theme_bw(base_size = 12) +
  
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major.y = element_line(
      colour = "grey88",
      linewidth = 0.3
    ),
    
    panel.grid.major.x = element_line(
      colour = "grey92",
      linewidth = 0.25
    ),
    
    axis.text.y = element_text(size = 10),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.box = "vertical"
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 1,
      byrow = TRUE
    ),
    shape = guide_legend(
      nrow = 2,
      byrow = TRUE
    )
  )

metric_plot



#--------------------------------------------------
# Save
#--------------------------------------------------

ggsave(
  filename = "figures/model_performance_metrics_combined_nep&bccm.png",
  plot = metric_plot,
  width = 190,
  height = 230,
  units = "mm",
  dpi = 600,
  bg = "white"
)


#just nep models for main figure 

keep_models <- c(
  "GLM_nep",
  "GLMM_nep",
  "GBM_nep",
  "XGBoost_nep"
)


plot_df_all <- bind_rows(
  plot_df_eelgrass,
  plot_df_surfgrass
) %>%
  filter(
    Model %in% keep_models,
    Metric != "Brier"
  ) %>%
  mutate(
    xmin = case_when(
      Metric %in% c("AUC", "Tjur", "Sensitivity", "Specificity") ~
        pmax(Value - SD, 0),
      Metric == "TSS" ~
        pmax(Value - SD, -1),
      TRUE ~
        Value - SD
    ),
    
    xmax = case_when(
      Metric %in% c("AUC", "Tjur", "Sensitivity", "Specificity") ~
        pmin(Value + SD, 1),
      Metric == "TSS" ~
        pmin(Value + SD, 1),
      TRUE ~
        Value + SD
    )
  )


plot_df_all <- plot_df_all %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "Tjur",
        "Sensitivity",
        "Specificity",
        "TSS",
        "Logloss"
      ),
      labels = c(
        "Area Under the Curve (AUC)",
        "Tjur's R²",
        "Sensitivity",
        "Specificity",
        "True Skill Statistic (TSS)",
        "Log Loss"
      )
    )
  )


plot_df_all <- plot_df_all %>%
  mutate(
    ModelFamily = case_when(
      grepl("^GLMM_", Model) ~ "GLMM",
      grepl("^GLM_", Model) ~ "GLM",
      grepl("^GBM_", Model) ~ "GBM",
      grepl("^XGBoost_", Model) ~ "XGBoost"
    )
  )

plot_df_all <- plot_df_all %>%
  mutate(
    ModelFamily = factor(
      ModelFamily,
      levels = c(
        "GLM",
        "GLMM",
        "GBM",
        "XGBoost"
      )
    )
  )

pd <- position_dodge(width = 0.8)

metric_plot_nep <- ggplot(
  plot_df_all,
  aes(
    x = Value,
    y = ModelFamily,
    colour = Validation,
    shape = Species,
    group = interaction(Validation, Species)
  )
) +
  
  geom_errorbar(
    aes(
      xmin = xmin,
      xmax = xmax
    ),
    orientation = "y",
    width = 0,
    position = pd,
    linewidth = 0.5,
    alpha = 0.8
  ) +
  
  geom_point(
    position = pd,
    size = 3
  ) +
  
  facet_wrap(
    ~Metric,
    ncol = 2,
    scales = "free_x"
  ) +
  
  scale_shape_manual(
    values = c(
      Eelgrass = 16,
      Surfgrass = 17
    )
  ) +
  
  scale_colour_manual(
    values = validation_cols
  ) +
  labs(
    x = "Metric value",
    y = "",
    colour = "Validation",
    shape = NULL
  ) +
  scale_x_continuous(
    labels = function(x) {
      ifelse(x == round(x), as.character(round(x)), sprintf("%.1f", x))
    }
  ) +
  theme_bw(base_size = 14) +
  
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major.y = element_line(
      colour = "grey88",
      linewidth = 0.3
    ),
    
    panel.grid.major.x = element_line(
      colour = "grey92",
      linewidth = 0.25
    ),
    
    axis.text.y = element_text(size = 12),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.box = "vertical"
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE
    ),
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  )

metric_plot_nep

### make eelgrass plot for presentation

# Filter to eelgrass and the three metrics
plot_df_eelgrass <- plot_df_all |>
  dplyr::filter(
    Species == "Eelgrass",
    Metric %in% c(
      "Area Under the Curve (AUC)",
      "Sensitivity",
      "Specificity"
    )
  ) |>
  dplyr::mutate(
    Metric = factor(
      Metric,
      levels = c(
        "Area Under the Curve (AUC)",
        "Sensitivity",
        "Specificity"
      )
    )
  )


# Version 1: Spatial
plot_spatial <- plot_df_eelgrass |>
  dplyr::filter(Validation == "Spatial")


# Version 2: Spatial + Temporal
plot_spatial_temporal <- plot_df_eelgrass |>
  dplyr::filter(
    Validation %in% c("Spatial", "Temporal")
  )


# Version 3: Add Independent
plot_with_independent <- plot_df_eelgrass |>
  dplyr::filter(
    Validation %in% c(
      "Spatial", "Temporal", "Independent"
    )
  )


# Version 4: Add Targeted
plot_all_validation <- plot_df_eelgrass |>
  dplyr::filter(
    Validation %in% c(
      "Spatial", "Temporal", "Independent", "Targeted"
    )
  )


# Function to create consistent plots



make_metric_plot <- function(data) {
  
  data <- data |>
    dplyr::mutate(
      Metric = factor(
        as.character(Metric),
        levels = c(
          "Area Under the Curve (AUC)",
          "Sensitivity",
          "Specificity"
        )
      )
    )
  
  ggplot(
    data,
    aes(
      x = Value,
      y = ModelFamily,
      colour = Validation,
      group = Validation
    )
  ) +
    geom_errorbar(
      aes(xmin = xmin, xmax = xmax),
      orientation = "y",
      width = 0,
      linewidth = 1,
      alpha = 0.8
    ) +
    geom_point(
      aes(fill = Validation),
      shape = 21,
      colour = "black",
      size = 4,
      stroke = 0.7,
      alpha = 0.75
    ) +
    scale_fill_manual(
      name = "Validation",
      values = validation_cols,
      breaks = c(
        "Spatial", "Temporal", "Independent", "Targeted"
      ),
      drop = FALSE
    ) +
    facet_wrap(
      ~Metric,
      ncol = 3,
      scales = "free_x"
    ) +
    ggh4x::facetted_pos_scales(
      x = list(
        Metric == "Area Under the Curve (AUC)" ~
          scale_x_continuous(
            limits = c(0.5, 1),
            breaks = seq(0.5, 1, by = 0.1),
            labels = function(x) {
              ifelse(
                x == 0 | x == 1,
                as.character(as.integer(x)),
                sprintf("%.1f", x)
              )
            },
            expand = c(0, 0)
          ),
        
        Metric == "Sensitivity" ~
          scale_x_continuous(
            limits = c(0, 1),
            breaks = seq(0, 1, by = 0.2),
            labels = function(x) {
              ifelse(
                x == 0 | x == 1,
                as.character(as.integer(x)),
                sprintf("%.1f", x)
              )
            },
            expand = c(0, 0)
          ),
        
        Metric == "Specificity" ~
          scale_x_continuous(
            limits = c(0, 1),
            breaks = seq(0, 1, by = 0.2),
            labels = function(x) {
              ifelse(
                x == 0 | x == 1,
                as.character(as.integer(x)),
                sprintf("%.1f", x)
              )
            },
            expand = c(0, 0)
          )
      )
    ) +
    scale_colour_manual(
      values = validation_cols,
      breaks = c(
        "Spatial", "Temporal", "Independent", "Targeted"
      ),
      drop = FALSE,
      guide = "none"
    ) +
    labs(
      title = NULL,
      x = "Metric value",
      y = "Model class"
    ) +
    theme_bw(base_size = 14) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      panel.grid = element_blank(),
      axis.text.y = element_text(size = 12),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      legend.box = "horizontal",
      panel.spacing.x = grid::unit(0.5, "cm"),
      panel.spacing.y = grid::unit(0.15, "cm")
    ) +
    guides(
      fill = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          shape = 21,
          colour = "black",
          alpha = 1,
          size = 4,
          stroke = 0.7
        )
      )
    )
}




# Generate all four presentation versions
metric_plot_v1 <- make_metric_plot(plot_spatial)

metric_plot_v2 <- make_metric_plot(plot_spatial_temporal)

metric_plot_v3 <- make_metric_plot(plot_with_independent)

metric_plot_v4 <- make_metric_plot(plot_all_validation)


# Display each version
metric_plot_v1
metric_plot_v2
metric_plot_v3
metric_plot_v4

ggsave(
  "./figures/eelgrass_metrics_presentationv1.png",
  metric_plot_v1,
  width = 12,
  height = 4.5,
  units = "in",
  dpi = 300
)

ggsave(
  "./figures/eelgrass_metrics_presentationv2.png",
  metric_plot_v2,
  width = 12,
  height = 4.5,
  units = "in",
  dpi = 300
)

ggsave(
  "./figures/eelgrass_metrics_presentationv3.png",
  metric_plot_v3,
  width = 12,
  height = 4.5,
  units = "in",
  dpi = 300
)
ggsave(
  "./figures/eelgrass_metrics_presentationv4.png",
  metric_plot_v4,
  width = 12,
  height = 4.5,
  units = "in",
  dpi = 300
)


# Heat map
heat_df_cat_eelgrass <- rank_table_pr_eelgrass %>%
  filter(grepl("_nep$", Model)) %>%
  mutate(
    Model = recode(
      Model,
      GLM_nep = "GLM",
      GLMM_nep = "GLMM",
      GBM_nep = "GBM",
      XGBoost_nep = "XGBoost"
    )
  ) %>%
  select(Model, Spatial, Temporal, Independent, Targeted, FinalScore) %>%
  arrange(desc(FinalScore)) %>%
  select(-FinalScore) %>%
  tibble::column_to_rownames("Model")
  
  # Rebuild heatmap legend (continuous percentile scale)
  heat_leg_plot_eelgrass <- ggplot(
    data.frame(
      x = seq(0, 1, length.out = 100),
      y = 1,
      val = seq(0, 1, length.out = 100)
    ),
    aes(x = x, y = y, fill = val)
  ) +
    geom_tile() +
    scale_fill_gradientn(
      colours = my_cols,
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0", "0.25", "0.50", "0.75", "1"),
      name = "Combined performance index",
      guide = guide_colorbar(
        direction = "horizontal",
        title.position = "top",
        title.hjust = 0.5,
        barwidth = unit(5, "cm"),
        barheight = unit(0.35, "cm"),
        ticks = TRUE
      )
    )+
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    )
  
  heat_leg_eelgrass <- cowplot::get_legend(heat_leg_plot_eelgrass)
  
  
  
  # Create heatmaps
  heat_plot_eelgrass <- as.ggplot(function() {
    pheatmap(
      heat_df_cat_eelgrass,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      show_rownames = TRUE,
      treeheight_row = 0,
      treeheight_col = 0,
      legend = FALSE,
      color = my_cols,
      breaks = breaks,
      cellwidth = 20,
      cellheight = 18,
      fontsize = 9,
      fontsize_row = 9,
      fontsize_col = 9
    )
  })

  
    # Heat map
  heat_df_cat_surfgrass <- rank_table_pr_surfgrass %>%
    filter(grepl("_nep$", Model)) %>%
    mutate(
      Model = recode(
        Model,
        GLM_nep = "GLM",
        GLMM_nep = "GLMM",
        GBM_nep = "GBM",
        XGBoost_nep = "XGBoost"
      )
    ) %>%
    select(Model, Spatial, Temporal, Independent, Targeted, FinalScore) %>%
    arrange(desc(FinalScore)) %>%
    select(-FinalScore) %>%
    tibble::column_to_rownames("Model")
  
  # Rebuild heatmap legend (continuous percentile scale)
  heat_leg_plot_surfgrass <- ggplot(
    data.frame(
      x = seq(0, 1, length.out = 100),
      y = 1,
      val = seq(0, 1, length.out = 100)
    ),
    aes(x = x, y = y, fill = val)
  ) +
    geom_tile() +
    scale_fill_gradientn(
      colours = my_cols,
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0", "0.25", "0.50", "0.75", "1"),
      name = "Combined performance index",
      guide = guide_colorbar(
        direction = "horizontal",
        title.position = "top",
        title.hjust = 0.5,
        barwidth = unit(5, "cm"),
        barheight = unit(0.35, "cm"),
        ticks = TRUE
      )
    )+
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    )
  
  heat_leg_surfgrass <- cowplot::get_legend(heat_leg_plot_surfgrass)
  
  # Create heatmaps
  heat_plot_surfgrass <- as.ggplot(function() {
    pheatmap(
      heat_df_cat_surfgrass,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      show_rownames = TRUE,
      treeheight_row = 0,
      treeheight_col = 0,
      legend = FALSE,
      color = my_cols,
      breaks = breaks,
      cellwidth = 20,
      cellheight = 18,
      fontsize = 9,
      fontsize_row = 9,
      fontsize_col = 9
    )
  })
  
  
  #--------------------------------------------------
  # Species titles
  #--------------------------------------------------
  
  eelgrass_heat <- plot_grid(
    ggdraw() +
      draw_label(
        "Eelgrass",
        x = 0.02,
        hjust = 0,
        fontface = "bold",
        size = 10
      ),
    heat_plot_eelgrass,
    ncol = 1,
    rel_heights = c(0.10, 1)
  )
  
  surfgrass_heat <- plot_grid(
    ggdraw() +
      draw_label(
        "Surfgrass",
        x = 0.02,
        hjust = 0,
        fontface = "bold",
        size = 10
      ),
    heat_plot_surfgrass,
    ncol = 1,
    rel_heights = c(0.10, 1)
  )
  #--------------------------------------------------
  # Stack heatmaps
  #--------------------------------------------------
  
  heat_panel <- plot_grid(
    eelgrass_heat,
    surfgrass_heat,
    heat_leg_eelgrass,
    ncol = 1,
    rel_heights = c(1, 1, 0.25)
  )
  
  #--------------------------------------------------
  # Final layout
  #--------------------------------------------------
  
  metric_plot_nep <- metric_plot_nep +
    #labs(tag = "A") +
    theme(
      plot.tag = element_text(
        face = "bold",
        size = 14
      ),
      plot.tag.position = c(0.01, 0.99)
    )
  
  
  final_plot <- plot_grid(
    metric_plot_nep,
    heat_panel,
    ncol = 2,
    rel_widths = c(3.1, 1.3)
  )
  
  final_plot
  
  
  # ggsave(
  #   filename = "figures/model_performance_metrics_heatmap_combined_nep.png",
  #   plot = final_plot,
  #   width = 200,
  #   height = 200,
  #   units = "mm",
  #   dpi = 600,
  #   bg = "white"
  # )
  
  
  ggsave(
    filename = "figures/model_performance_metrics_heatmap_combined_nep.pdf",
    plot = final_plot,
    device = cairo_pdf,
    width = 180,
    height = 180,
    units = "mm",
    bg = "white"
  )
  
  
  
  
  
  
  
  
  
  
  
  # ---- Combine legends using patchwork/cowplot wrapping ----
  legend_row <- wrap_elements(model_leg_surfgrass) + wrap_elements(heat_leg_surfgrass) +
    plot_layout(
      ncol = 2,
      widths = c(2, 2)
    )
  
  eelgrass_title <- ggplot() +
    annotate(
      "text",
      x = -0.15, y = 0.5,
      label = "Eelgrass",
      hjust = 0,
      size = 4,        # reduce from 6
      fontface = "bold"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void()
  
  surfgrass_title <- ggplot() +
    annotate(
      "text",
      x = -0.15, y = 0.5,
      label = "Surfgrass",
      hjust = 0,
      size = 4,
      fontface = "bold"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void()
  
  
  # ---- Final figure ----
  final_plot_seagrass <-
    eelgrass_title /
    combined_plot_eelgrass /
    surfgrass_title /
    combined_plot_surfgrass /
    legend_row +
    plot_layout(heights = c(0.06, 1, 0.06, 1, 0.4))
  final_plot_seagrass
  
  
  ggsave(
    filename = "figures/model_performance_seagrass.png",
    plot = final_plot_seagrass,
    width = 190,
    height = 250,
    units = "mm",
    dpi = 600,
    bg = "white"
  )

  
  
  # Old plots versions
  
  # metric_plot_eelgrass <- ggplot(
  #   plot_df_eelgrass,
  #   aes(x = PlotValue, y = Metric, colour = Model)
  # ) +
  #   geom_errorbar(
  #     aes(xmin = xmin, xmax = xmax),
  #     linewidth = 0.5,
  #     alpha = 0.7,
  #     na.rm = TRUE,
  #     position = position_dodge(width = 0.7)
  #   ) +
  #   geom_point(
  #     shape = 16,      # solid circle
  #     size = 1.5,
  #     alpha = 0.85,
  #     position = position_dodge(width = 0.7)
  #   ) +
  #   facet_wrap(~Validation, nrow = 2) +
  #   scale_colour_manual(
  #     values = model_cols,
  #     breaks = model_order
  #   ) +
  #   scale_x_continuous(
  #     limits = c(0, 1),
  #     breaks = seq(0, 1, 0.2),
  #     labels = function(x) ifelse(x %in% c(0, 1), as.character(x), sprintf("%.1f", x)),
  #     expand = expansion(mult = c(0.01, 0.01))
  #   ) +
  #   labs(
  #     x = "Metric value",
  #     y = NULL,
  #     colour = "Model"
  #   ) +
  #   theme_bw(base_size = 13) +
  #   theme(
  #     panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4),
  #     panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
  #     panel.grid.minor = element_blank(),
  #     strip.background = element_blank(),
  #     strip.text = element_text(face = "bold", size = 12),
  #     legend.position = "bottom",
  #     legend.title = element_text(face = "bold"),
  #     legend.text = element_text(size = 10),
  #     legend.spacing.x = unit(0.5, "cm")
  #   ) +
  #   guides(
  #     colour = guide_legend(
  #       nrow = 4,
  #       byrow = TRUE
  #     )
  #   )
  # 
  # # Extract model legend BEFORE removing it
  # model_leg_eelgrass <- cowplot::get_legend(
  #   metric_plot_eelgrass +
  #     theme(legend.position = "bottom")
  # )
  # 
  # # Remove legend from the plot used in the figure
  # metric_plot_eelgrass_noleg <- metric_plot_eelgrass +
  #   theme(legend.position = "none")
  # 
  # eelgrass_tags <- data.frame(
  #   Validation = factor(
  #     c("Spatial", "Temporal", "Independent", "Targeted"),
  #     levels = c("Spatial", "Temporal", "Independent", "Targeted")
  #   ),
  #   Metric = factor("AUC", levels = levels(plot_df_eelgrass$Metric)),
  #   x = 0.02,
  #   lab = c("A", "B", "C", "D")
  # )
  # 
  # metric_plot_eelgrass_noleg <- metric_plot_eelgrass_noleg +
  #   geom_text(
  #     data = eelgrass_tags,
  #     aes(x = x, y = Metric, label = lab),
  #     inherit.aes = FALSE,
  #     hjust = 0,
  #     vjust = 0.5,
  #     fontface = "bold",
  #     size = 5
  #   )
  
  
  # metric_plot_surfgrass <- ggplot(
  #   plot_df_surfgrass,
  #   aes(x = PlotValue, y = Metric, colour = Model)
  # ) +
  #   geom_errorbar(
  #     aes(xmin = xmin, xmax = xmax),
  #     linewidth = 0.5,
  #     alpha = 0.7,
  #     na.rm = TRUE,
  #     position = position_dodge(width = 0.7)
  #   ) +
  #   geom_point(
  #     shape = 16,      # solid circle
  #     size = 1.5,
  #     alpha = 0.85,
  #     position = position_dodge(width = 0.7)
  #   ) +
  #   facet_wrap(~Validation, nrow = 2) +
  #   scale_colour_manual(
  #     values = model_cols,
  #     breaks = model_order
  #   ) +
  #   scale_x_continuous(
  #     limits = c(0, 1),
  #     breaks = seq(0, 1, 0.2),
  #     labels = function(x) ifelse(x %in% c(0, 1), as.character(x), sprintf("%.1f", x)),
  #     expand = expansion(mult = c(0.01, 0.01))
  #   ) +
  #   labs(
  #     x = "Metric value",
  #     y = NULL,
  #     colour = "Model"
  #   ) +
  #   theme_bw(base_size = 13) +
  #   theme(
  #     panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4),
  #     panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
  #     panel.grid.minor = element_blank(),
  #     strip.background = element_blank(),
  #     strip.text = element_text(face = "bold", size = 12),
  #     legend.position = "bottom",
  #     legend.title = element_text(face = "bold"),
  #     legend.text = element_text(size = 10),
  #     legend.spacing.x = unit(0.5, "cm")
  #   ) +
  #   guides(
  #     colour = guide_legend(
  #       nrow = 4,
  #       byrow = TRUE
  #     )
  #   )
  # 
  # # Extract model legend BEFORE removing it
  # model_leg_surfgrass <- cowplot::get_legend(
  #   metric_plot_surfgrass +
  #     theme(legend.position = "bottom")
  # )
  # 
  # # Remove legend from the plot used in the figure
  # metric_plot_surfgrass_noleg <- metric_plot_surfgrass +
  #   theme(legend.position = "none")
  # 
  # surfgrass_tags <- data.frame(
  #   Validation = factor(
  #     c("Spatial", "Temporal", "Independent", "Targeted"),
  #     levels = c("Spatial", "Temporal", "Independent", "Targeted")
  #   ),
  #   Metric = factor("AUC", levels = levels(plot_df_surfgrass$Metric)),
  #   x = 0.02,
  #   lab = c("F", "G", "H", "I")
  # )
  # 
  # metric_plot_surfgrass_noleg <- metric_plot_surfgrass_noleg +
  #   geom_text(
  #     data = surfgrass_tags,
  #     aes(x = x, y = Metric, label = lab),
  #     inherit.aes = FALSE,
  #     hjust = 0,
  #     vjust = 0.5,
  #     fontface = "bold",
  #     size = 5
  #   )
  