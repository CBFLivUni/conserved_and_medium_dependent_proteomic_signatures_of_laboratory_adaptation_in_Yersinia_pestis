## Set up ####
library(tidytable)
library(ggplot2)
library(readxl)
library(janitor)
library(ggdist)
library(limma)
library(pROC)
library(conflicted)
library(stringr)
library(UpSetR)
library(VennDiagram)
library(patchwork)
library(ggpubr)

# Resolve conflicts 
conflicts_prefer(tidytable::filter)
conflicts_prefer(tidytable::`%in%`)

conflicts_prefer(tidytable::mutate)

# Import useful functions and dataframes
source("code/00_functions.R")
load("output/04_differential_abundance/environment.RData")

# read in imputed datasets 
#PXD002955
PXD002955_mp_log2_df <- fread("output/03_imputation/pxd002955_70_minprob_log2.csv") |>
  as.data.frame()

rownames(PXD002955_mp_log2_df) <- PXD002955_mp_log2_df$V1
PXD002955_mp_log2_df <- PXD002955_mp_log2_df[,-1]

#PXD002961
PXD002961_mp_log2_df <- fread("output/03_imputation/pxd002961_70_minprob_log2.csv") |>
  as.data.frame()

rownames(PXD002961_mp_log2_df) <- PXD002961_mp_log2_df$V1
PXD002961_mp_log2_df <- PXD002961_mp_log2_df[,-1]


# read in original NA matrices
PXD002955_log2_NA <- fread("proc/03_imputation/PXD002955_log2_NA.csv") |>
  as.matrix()
rownames(PXD002955_log2_NA) <- PXD002955_log2_NA[,1]
PXD002955_log2_NA <- PXD002955_log2_NA[,-1]


PXD002961_log2_NA <- fread("proc/03_imputation/PXD002961_log2_NA.csv") |>
  as.matrix()
rownames(PXD002961_log2_NA) <- PXD002961_log2_NA[,1]
PXD002961_log2_NA <- PXD002961_log2_NA[,-1]


dstl_chl_log2_NA <- fread("proc/03_imputation/dstl_chl_log2_NA.csv") |>
  as.matrix()
rownames(dstl_chl_log2_NA) <- dstl_chl_log2_NA[,1]
dstl_chl_log2_NA <-  dstl_chl_log2_NA[,-1]


# Set theme 
theme_set(theme_bw_black(base_size = 14))

# Colourblind-friendly palette
col_palette <- as.vector(palette.colors())


## ROC Curve analysis #####
## Identify protein biomarkers with ROC AUC 
## Investigation 1: Compare Zero and MinProb imputation within BHI media
# Compare two sets of DA prots identified with limma: 
# Set A: Zero imputed
da_set_zero <- lab_vs_wild_da |>
  filter(pval_under_05 == T) |>
  pull(prot_id)

# Set B: MinProb imputed
da_set_mp <- lab_vs_wild_mp_da |>
  filter(pval_under_05 == T) |>
  pull(prot_id)


# Define ROC analysis helper function
run_roc_analysis <- function(prot_ids, df_long) {
  # filter to ids of interest
  df_filtered <- df_long |> filter(prot_id %in% prot_ids)
  
  rocs <- lapply(unique(df_filtered$prot_id), function(pid) {
    roc(group ~ log2_dlfq, 
        data = df_filtered, 
        subset = (prot_id == pid),
        auc = TRUE, 
        ci = TRUE)
  })
  
  names(rocs) <- unique(df_filtered$prot_id)
  
  roc_stats(rocs) |>
    mutate(label = paste0(
      predictor, " (AUC: ", round(auc, 3),
      ", 95% CI: ", round(ci_lower_95, 3),
      "-", round(ci_upper_95, 3), ")"
    ))
}

# Produce long format minprob table
dstl_bhi_log2_minprob_long <- longform_with_meta(dstl_bhi_log2_minprob_mat, "log2_dlfq", meta)

# Compute ROC stats 
da_set_zero_roc_stats <- run_roc_analysis(da_set_zero, dstl_bhi_mq_dlfq_log2_long)
da_set_mp_roc_stats <- run_roc_analysis(da_set_mp, dstl_bhi_log2_minprob_long)

# How many proteins with AUC=1 in each? How many overlap? How many are unique? 
perfect_roc_zero_prots <- da_set_zero_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_zero_prots)

perfect_roc_mp_prots <- da_set_mp_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_mp_prots)

length(intersect(perfect_roc_zero_prots, perfect_roc_mp_prots))  
length(setdiff(perfect_roc_zero_prots, perfect_roc_mp_prots)) 
length(setdiff(perfect_roc_mp_prots, perfect_roc_zero_prots)) 


# Dstl_CHL ####
# Repeat auroc in CHL
dstl_chl_log2_minprob_long <- longform_with_meta(dstl_chl_log2_minprob_mat,
                                                    "log2_dlfq", meta_dstl_chl)

## ROC Curve analysis #####
## Identify protein biomarkers with ROC AUC 
da_set_chl_mp <- lab_vs_wild_mp_da_chl |>
  filter(pval_under_05) |>
  pull(prot_id)

# Compute ROC stats 
da_set_chl_mp_roc_stats <- run_roc_analysis(da_set_chl_mp, dstl_chl_log2_minprob_long)

perfect_roc_chl_mp_prots <- da_set_chl_mp_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_chl_mp_prots)

# How many perfect biomarkers overlap between CHL and BHI sets? 
# CO92-only comparison
length(intersect(perfect_roc_mp_prots, perfect_roc_chl_mp_prots))
length(setdiff(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)) 
length(setdiff(perfect_roc_chl_mp_prots, perfect_roc_mp_prots))


# Pull IDs for 48 overlapping perfect biomarkers in BHI and CHL
dstl_perfect_biomarkers <- intersect(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)


# Investigate how many have the same or opposite directions of fold change
# Add dataset label to da tables for ease combining
lab_vs_wild_mp_da <- lab_vs_wild_mp_da |>
  mutate(dataset = "Dstl_BHI")
lab_vs_wild_mp_da_chl <- lab_vs_wild_mp_da_chl |>
  mutate(dataset = "Dstl_CHL")

# Combine into one table and pivot
fc_dstl_all <- bind_rows(lab_vs_wild_mp_da, lab_vs_wild_mp_da_chl) |>
  select(prot_id, dataset, logFC) |>
  pivot_wider(names_from = dataset, values_from = logFC)

# Add col to classify direction - all relative to BHI for ease of naming
fc_dstl_all <- fc_dstl_all |>
  mutate(direction_class = case_when(
    Dstl_BHI * Dstl_CHL > 0 ~ "Same_direction",
    Dstl_BHI > 0 & Dstl_CHL < 0 ~ "Up_in_BHI",
    Dstl_BHI < 0 & Dstl_CHL > 0 ~ "Down_in_BHI"
  ))

fc_dstl_all |> 
  filter(prot_id %in% dstl_perfect_biomarkers) |>
  tidytable::count(direction_class) #|>
#  tinytable::tt()


# Plot the 49
# Add metadata to data frames for plotting 
# read in functional annotations from bv-brc 
bvbrc_pestis_features <- read.csv("raw/annotation/BVBRC_genome_feature.csv") |>
  clean_names()

# select relevant cols
bvbrc_pestis_features <- bvbrc_pestis_features |>
  select(brc_id,gene_symbol,product) # |>
#  mutate(brc_id = gsub("fig\\|", "", brc_id))

# add product, imputed info to long tables 
dstl_bhi_log2_minprob_long <- dstl_bhi_log2_minprob_long |>
  left_join(bvbrc_pestis_features, by = c("prot_id" = "brc_id")) |>
  mutate( imputed = is.na(dstl_bhi_mq_dlfq_NA_log2[cbind(prot_id, sample_id)]))

dstl_chl_log2_minprob_long<- dstl_chl_log2_minprob_long |>
  left_join(bvbrc_pestis_features, by = c("prot_id" = "brc_id")) |>
  mutate(imputed = is.na(dstl_chl_log2_NA[cbind(prot_id,sample_id)]))

## Combine datasets for plotting
plot_df <- bind_rows(
  dstl_bhi_log2_minprob_long |> mutate(dataset = "Dstl_BHI"),
  dstl_chl_log2_minprob_long |> mutate(dataset = "Dstl_CHL")
) |>
  filter(prot_id %in% dstl_perfect_biomarkers) |>
  mutate(
    short_id = str_remove(prot_id, "^fig\\|214092\\.21\\."),
    product_clean = str_remove(product, " \\(.*"),
    label_wrapped = str_wrap(paste0(short_id, ": ", product_clean), width = 55)
  ) |>
  left_join(fc_dstl_all |> select(prot_id, direction_class), by = "prot_id")

# Separate by FC direction 
plot_list_same_direction <- plot_df |>
  filter(direction_class == "Same_direction") |>
  pull(prot_id) |>
  unique()

# # Empty list to store plots
# plots_list_same <- list()
# 
# # plot
# 
# for (prot in plot_list_same_direction) {
#   
#   prot_df <- plot_df |>
#     filter(prot_id == prot)
#   
#   prot_label <- unique(prot_df$label_wrapped)
#   
#   p <- ggplot(prot_df, aes(x = log2_dlfq, y = group, fill = group)) +
#     geom_boxplot(outlier.shape = NA) +
#     geom_swarm(aes(colour = imputed), alpha = 0.6) +
#     scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
#     scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
#     facet_wrap(~ dataset, scales = "free_x", ncol = 2) +
#     labs(
#       x = NULL,
#       y = "log2 dLFQ Intensity",
#       fill = "Group"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(
#       legend.position = "bottom",
#       strip.text = element_text(size = 12),
#       axis.text.y =element_blank()
#     ) +
#     ggtitle(prot_label)
#   
#   plots_list_same[[prot]] <- p
# }
# 
# wrap_plots(plots_list_same[1:9], ncol = 3,
#            guides = "collect")
# 
# wrap_plots(plots_list_same[10:18], ncol = 3,
#            guides = "collect")
# 
# wrap_plots(plots_list_same[19:20],
#            guides = "collect")

# Separate by FC direction 
plot_list_up_bhi <- plot_df |>
  filter(direction_class == "Up_in_BHI") |>
  pull(prot_id) |>
  unique()

# Separate by FC direction 
plot_list_down_bhi <- plot_df |>
  filter(direction_class == "Down_in_BHI") |>
  pull(prot_id) |>
  unique()

############################################################################
# PNNL dataset comparison ####

# Convert to long format dataframes
PXD002955_mp_log2_df_long  <- longform_with_meta(PXD002955_mp_log2_df,
                                                      "log2_dlfq", meta_PXD002955)

PXD002961_mp_log2_df_long <- longform_with_meta(PXD002961_mp_log2_df,
                                                     value_col = "log2_dlfq", meta_PXD002961)

auroc_mp_2955 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002955_mp_log2_df_long)
auroc_mp_2961 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002961_mp_log2_df_long)

### ID proteins that overlap with consensus Dstl proteins 
high_auroc_mp_2955 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002955_mp_log2_df_long) |>
  filter(auc > 0.95) |>
  pull(predictor)


high_auroc_mp_2961 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002961_mp_log2_df_long) |>
  filter(auc > 0.95) |>
  pull(predictor)

# For now, focus on proteins common to all
# Could return to analyse BHI only/CHL vs the two PNNL sets at a later date
intersect(high_auroc_mp_2955, high_auroc_mp_2961) # 5 are common to both 

perfect_biomarkers_all_4 <- intersect(high_auroc_mp_2955, high_auroc_mp_2961)

# 2 perfect biomarkers overlap in all 4 datasets!

# For the simulated data, there are no overlaps - give 5 random proteins so that 
# code runs
simulated_data <- TRUE
perfect_biomarkers_all_4 <- if(simulated_data) dstl_perfect_biomarkers[1:5] else{
  intersect(high_auroc_mp_2955, high_auroc_mp_2961)
}

### Plot the "perfect" biomarkers identified in all 4 rf-imputed sets with high AUC 

PXD002955_mp_log2_df_long <- PXD002955_mp_log2_df_long |>
  left_join(bvbrc_pestis_features, by = c("prot_id" = "brc_id")) |>
  mutate( imputed = is.na(PXD002955_log2_NA[cbind(prot_id, sample_id)]))

PXD002961_mp_log2_df_long <- PXD002961_mp_log2_df_long |>
  left_join(bvbrc_pestis_features, by = c("prot_id" = "brc_id")) |>
  mutate( imputed = is.na(PXD002961_log2_NA[cbind(prot_id,sample_id)]))


## 3: Combine all datasets for plotting
plot_df <- bind_rows(
  PXD002955_mp_log2_df_long |> mutate(dataset = "PXD002955"),
  PXD002961_mp_log2_df_long |> mutate(dataset = "PXD002961"),
  dstl_bhi_log2_minprob_long |> mutate(dataset = "Dstl_BHI"),
  dstl_chl_log2_minprob_long |> mutate(dataset = "Dstl_CHL")
) |>
  filter(prot_id %in% perfect_biomarkers_all_4) |>
  mutate(
    short_id = str_remove(prot_id, "^fig\\|214092\\.21\\."),
    product_clean = str_remove(product, " \\(.*"),
    label_wrapped = str_wrap(paste0(short_id, ": ", product_clean), width = 40)
  )

# define order of proteins so that the two with AUC=1 are at the top 
if(simulated_data){
  plot_df$prot_id <- factor(plot_df$prot_id)
} else {
  ordered_prots <- c("fig|214092.21.peg.752", "fig|214092.21.peg.757", "fig|214092.21.peg.751",
                     "fig|214092.21.peg.1697", "fig|214092.21.peg.4267")
  
  plot_df$prot_id <- factor(plot_df$prot_id, levels = ordered_prots)
}


## 4: Plot
prot_plot_list <- levels(plot_df$prot_id)

plots <- list()

for (prot in prot_plot_list) {
  
  prot_df <- plot_df |>
    filter(prot_id == prot)
  
  prot_label <- unique(prot_df$label_wrapped)
  
  p <- ggplot(prot_df, aes(x = log2_dlfq, y = group, fill = group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_swarm(aes(colour = imputed), alpha = 0.6) +
    scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
    facet_wrap(~ dataset, scales = "free_x", ncol = 2) +
    labs(
      x = "log2 dLFQ Intensity",
      y = NULL,
      fill = "Group"
    ) +
    theme_bw_black(base_size = 12) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 10),
      axis.text.y =element_blank()
    ) +
    ggtitle(prot_label)
  
  plots[[prot]] <- p
}



# extract a legend from the first plot
leg <- get_legend(plots[[1]] + theme(legend.position = "right"))

# then remove legends from each plot
plots_no_legend <- lapply(plots, function(p) p + theme(legend.position = "none"))

lay <- area(
  t = c(1,1,2,2,3,3),
  l = c(1,2,1,2,1,2),
  b = c(1,1,2,2,3,3),
  r = c(1,2,1,2,1,2)
)

final_plot <- (
  plots_no_legend[[1]] + 
    plots_no_legend[[2]] +
    plots_no_legend[[3]] +
    plots_no_legend[[4]] +
    plots_no_legend[[5]] +
    leg
) + plot_layout(design = lay)

final_plot

ggsave(
  "output/07_MS_figures/fig4_perfect_biomarkers_A4.pdf",
  plot = final_plot,
  width = 8.27,
  height = 11.69,
  units = "in"
)

if(!file.exists("output/05_auroc_biomarker_ID")){
  dir.create("output/05_auroc_biomarker_ID")
}

save.image("output/05_auroc_biomarker_ID/environment.RData")
