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
source("code/00_settings.R") # simulated_data flag
load("output/04_differential_abundance/environment.RData")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/05_auroc_biomarker_ID",
            "proc/05_AUROC_biomarker_ID")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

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
da_set_bhi_mp_roc_stats <- run_roc_analysis(da_set_mp, dstl_bhi_log2_minprob_long)

# save for stats 
write.csv(da_set_bhi_mp_roc_stats, "output/05_auroc_biomarker_ID/bhi_da_mp_roc_stats.csv")
saveRDS(da_set_bhi_mp_roc_stats, "output/05_auroc_biomarker_ID/da_set_bhi_mp_roc_stats.rds")

# How many proteins with AUC=1 in each? How many overlap? How many are unique? 
perfect_roc_zero_prots <- da_set_zero_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_zero_prots) # 454

perfect_roc_mp_prots <- da_set_bhi_mp_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_mp_prots) # 487

saveRDS(perfect_roc_mp_prots, "proc/05_AUROC_biomarker_ID/perfect_roc_mp_bhi_prots.rds")

length(intersect(perfect_roc_zero_prots, perfect_roc_mp_prots)) # 451 overlap 
length(setdiff(perfect_roc_zero_prots, perfect_roc_mp_prots)) # 3 in zero imputed that are not in mp
length(setdiff(perfect_roc_mp_prots, perfect_roc_zero_prots)) # 36 additional in mp that were not in zero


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

# save for stats 
write.csv(da_set_chl_mp_roc_stats, "output/05_auroc_biomarker_ID/chl_da_mp_roc_stats.csv")
saveRDS(da_set_chl_mp_roc_stats, "output/05_auroc_biomarker_ID/da_set_chl_mp_roc_stats.rds")

perfect_roc_chl_mp_prots <- da_set_chl_mp_roc_stats |>
  filter(auc == 1) |>
  pull(predictor)
length(perfect_roc_chl_mp_prots) # 110

saveRDS(perfect_roc_chl_mp_prots, "proc/05_AUROC_biomarker_ID/perfect_roc_chl_mp_prots.rds")

# How many DA proteins overlap between CHL and BHI sets?
length(intersect(da_set_mp, da_set_chl_mp)) # 377
length(setdiff(da_set_mp, da_set_chl_mp)) # 686 in BHI that are not DA in CHL
length(setdiff(da_set_chl_mp, da_set_mp)) # 119 in CHL that are not DA in BHI


# How many perfect biomarkers overlap between CHL and BHI sets? 
# CO92-only comparison
length(intersect(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)) # 49 overlap 
length(setdiff(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)) # 438 in BHI that are not in CHL
length(setdiff(perfect_roc_chl_mp_prots, perfect_roc_mp_prots)) # 61 in CHL that are not in BHI


# Pull IDs for 48 overlapping perfect biomarkers in BHI and CHL
dstl_perfect_biomarkers <- intersect(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)

# Pull IDs for media-specific biomarkers in BHI and CHL
bhi_perfect_biomarkers <- setdiff(perfect_roc_mp_prots, perfect_roc_chl_mp_prots)
chl_perfect_biomarkers <- setdiff(perfect_roc_chl_mp_prots, perfect_roc_mp_prots)

saveRDS(dstl_perfect_biomarkers, "output/05_auroc_biomarker_ID/perfect_biomarkers_shared.rds")
saveRDS(bhi_perfect_biomarkers, "output/05_auroc_biomarker_ID/bhi_only_perfect_biomarkers.rds")
saveRDS(chl_perfect_biomarkers, "output/05_auroc_biomarker_ID/chl_only_perfect_biomrkers.rds")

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
    Dstl_BHI > 0 & Dstl_CHL > 0 ~ "Same_Up",
    Dstl_BHI < 0 & Dstl_CHL < 0 ~ "Same_Down",
    Dstl_BHI > 0 & Dstl_CHL < 0 ~ "Up_in_BHI",
    Dstl_BHI < 0 & Dstl_CHL > 0 ~ "Down_in_BHI"
  ))

fc_dstl_all |> 
  filter(prot_id %in% dstl_perfect_biomarkers) |>
  count(direction_class) #|>
#  tinytable::tt()


# Retrieve the 49 for plotting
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

# save
saveRDS(dstl_bhi_log2_minprob_long, 
        "proc/05_AUROC_biomarker_ID/dstl_bhi_log2_minprob_long.rds")

# save
saveRDS(dstl_chl_log2_minprob_long, 
        "proc/05_AUROC_biomarker_ID/dstl_chl_log2_minprob_long.rds")

## Combine datasets for plotting
plot_df_perf_markers <- bind_rows(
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

# Biomarkers with same direction of fold change in both media:
# Separate by FC direction up and down for separate figures
plot_list_same_direction_up <- plot_df_perf_markers |>
  filter(direction_class == "Same_Up") |>
  pull(prot_id) |>
  unique()

plot_list_same_direction_down <- plot_df_perf_markers |>
  filter(direction_class == "Same_Down") |>
  pull(prot_id) |>
  unique()

# Biomarkers with opposite direction of fold change in each media:
# Separate by FC direction 

# Proteins that were up in BHI lab, down in CHL lab
plot_list_up_bhi <- plot_df_perf_markers |>
  filter(direction_class == "Up_in_BHI") |>
  pull(prot_id) |>
  unique()

#  Proteins that were down in BHI lab, up in CHL lab
plot_list_down_bhi <- plot_df_perf_markers |>
  filter(direction_class == "Down_in_BHI") |>
  pull(prot_id) |>
  unique()

# These are all plotted in 07b_supplementary manuscript figures

############################################################################
# PNNL dataset comparison ####

# Convert to long format dataframes
PXD002955_mp_log2_df_long  <- longform_with_meta(PXD002955_mp_log2_df,
                                                 "log2_dlfq", meta_PXD002955)

PXD002961_mp_log2_df_long <- longform_with_meta(PXD002961_mp_log2_df,
                                                value_col = "log2_dlfq", meta_PXD002961)

auroc_mp_2955 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002955_mp_log2_df_long)
# How many with AUC > 0.95, AUC > 0.8? 
nrow(auroc_mp_2955[auc > 0.8,])
nrow(auroc_mp_2955[auc > 0.95,])

auroc_mp_2961 <- run_roc_analysis(dstl_perfect_biomarkers, PXD002961_mp_log2_df_long)
# How many with AUC > 0.95, AUC > 0.8? 
nrow(auroc_mp_2961[auc > 0.8,])
nrow(auroc_mp_2961[auc > 0.95,])

# save 
saveRDS(auroc_mp_2955, "output/05_auroc_biomarker_ID/auroc_mp_2955.rds")
saveRDS(auroc_mp_2961, "output/05_auroc_biomarker_ID/auroc_mp_2961.rds")

# Generate some numbers - how many proteins per pnnl dataset? Whats the overlap with
# BHI/CHL? 

# how many intersect with BHI?
# pull all detected prot ids 
PXD002955_prots <- PXD002955_mp_log2_df_long |>
  select(prot_id) |>
  unique() |>
  pull()

length(PXD002955_prots) # 696

PXD002961_prots <- brc_PXD002961_mq_dlfq_log2_long |>
  select(prot_id) |>
  unique() |>
  pull()

length(PXD002961_prots) # 694

bhi_prots <- dstl_bhi_mq_dlfq_long |>
  select(prot_id) |>
  unique() |>
  pull()

chl_prots <- dstl_chl_mq_dlfq_log2_long |>
  select(prot_id) |>
  unique() |>
  pull()

length(intersect(bhi_prots, PXD002955_prots)) # 684 
length(intersect(bhi_prots, PXD002961_prots)) # 681

length(intersect(chl_prots, PXD002955_prots)) # 630
length(intersect(chl_prots, PXD002961_prots)) # 628

perf_55 <- intersect(dstl_perfect_biomarkers, PXD002955_prots)
perf_61 <- intersect(dstl_perfect_biomarkers, PXD002961_prots)


length(intersect(perf_55, perf_61))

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

# add the one perfect in bhi grown only for plotting 
perfect_biomarkers_all_4 <- c(perfect_biomarkers_all_4, "fig|214092.21.peg.248")

# 2 perfect biomarkers overlap in all 4 datasets!

# For the simulated data, there are no overlaps - give 6 arbitrary proteins (the 
# 6 panels of Figure 5 in 07) so that the code runs. 'simulated_data' is set 
# in code/00_settings.R
perfect_biomarkers_all_4 <- if(simulated_data) dstl_perfect_biomarkers[1:6] else{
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
plot_df_all_datasets <- bind_rows(
  PXD002955_mp_log2_df_long |> mutate(dataset = "PXD002955"),
  PXD002961_mp_log2_df_long |> mutate(dataset = "PXD002961"),
  dstl_bhi_log2_minprob_long |> mutate(dataset = "Dstl_BHI"),
  dstl_chl_log2_minprob_long |> mutate(dataset = "Dstl_CHL")
) |>
  filter(prot_id %in% perfect_biomarkers_all_4) |>
  mutate(
    short_id = str_remove(prot_id, "^fig\\|214092\\.21\\."),
    product_clean = str_remove(product, " \\(.*"),
    label_wrapped = str_wrap(paste0(short_id, ": ", product_clean), width = 40),
    group = case_when(
      group == "Lab" ~ "LP",
      group == "Wildtype" ~ "MP"
    )
  )

saveRDS(plot_df_all_datasets, "proc/05_AUROC_biomarker_ID/plot_df_all_datasets.rds")


# Pull BHI-only perfect biomarkers 
# How many of the perfect biomarkers were detected in the pnnl datasets? 

bhi_2995 <- intersect(bhi_perfect_biomarkers, rownames(PXD002955_mp_log2_df))
bhi_2961 <- intersect(bhi_perfect_biomarkers, rownames(PXD002961_mp_log2_df))
length(intersect(bhi_2995, bhi_2995)) #241

## ID proteins that overlap with bhi only perfect biomarkers
auroc_bhi_perf_2955 <- run_roc_analysis(bhi_perfect_biomarkers, PXD002955_mp_log2_df_long)

nrow(auroc_bhi_perf_2955[auc > 0.8, ]) # 66
nrow(auroc_bhi_perf_2955[auc > 0.95]) # 19
nrow(auroc_bhi_perf_2955[auc == 1]) # 1

auroc_bhi_perf_2961 <- run_roc_analysis(bhi_perfect_biomarkers, PXD002961_mp_log2_df_long)

nrow(auroc_bhi_perf_2961[auc > 0.8, ]) # 88
nrow(auroc_bhi_perf_2961[auc > 0.95]) # 27
nrow(auroc_bhi_perf_2961[auc == 1]) # 11

intersect(auroc_bhi_perf_2955$predictor, auroc_bhi_perf_2961$predictor)

union(auroc_bhi_perf_2955[auc > 0.95, predictor], auroc_bhi_perf_2961[auc > 0.95, predictor])
intersect(auroc_bhi_perf_2955[auc > 0.95, predictor], auroc_bhi_perf_2961[auc > 0.95, predictor])

# add the one additional perfect biomarker to figure 5 plot
# Plotting is undertaken in 07_manuscript_figures.R

save.image("output/05_auroc_biomarker_ID/environment.RData")
