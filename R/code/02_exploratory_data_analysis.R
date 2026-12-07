## Set up ####
library(tidytable)
library(ggplot2)
library(readxl)
library(UpSetR)
library(limma)
library(conflicted)
library(RColorBrewer)
library(pheatmap)
library(patchwork)
library(factoextra)
library(FactoMineR)


# Resolve conflicts 
conflicts_prefer(tidytable::filter)
conflicts_prefer(tidytable::`%in%`)

# Load functions
source("code/00_functions.R")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/02_exploratory_data_analysis",
            "proc/02_exploratory_data_analysis")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Set theme 
theme_set(theme_bw_black(base_size = 12))

# Colourblind-friendly palette
col_palette <- as.vector(palette.colors())

## Import data - Dstl BHI dataset ####

# Protein intensities from direct LFQ (dLFQ)
# For plotting we will keep missing values as zeros for now 

dstl_bhi_mq_dlfq <- fread(
  "raw/dstl_bhi/txt/peptides.txt.protein_intensities.tsv"
) |>
  as.matrix(rownames = "protein")

# Remove reference samples included as MS controls 
dstl_bhi_mq_dlfq <- dstl_bhi_mq_dlfq[, !colnames(dstl_bhi_mq_dlfq) %in% c("pest_ref01", "pest_ref02", "pest_ref03")]

# Clean up protein IDs (remove stray 'fig' suffix)
rownames(dstl_bhi_mq_dlfq) <- gsub("fig$", "", rownames(dstl_bhi_mq_dlfq))

# Metadata
meta <- read_xlsx("proc/01_qc/meta_msdap.xlsx") |>
  select(-`...1`) |>
  mutate(
    sample_id = gsub("_", "", shortname)) |>
  # remove reference samples
  filter(!(sample_id %in% c("ref01", "ref02", "ref03")))

saveRDS(meta, "proc/02_exploratory_data_analysis/meta_bhi.rds")

# Check all samples in meta are in dlfq table (and vice versa)
all(meta$sample_id %in% colnames(dstl_bhi_mq_dlfq))
all(colnames(dstl_bhi_mq_dlfq) %in% meta$sample_id)


# Reorder columns to match meta 
dstl_bhi_mq_dlfq <- dstl_bhi_mq_dlfq[, meta$sample_id]

### Export gene IDs ####

# Extract IDs to match Uniprot gene names and BV-BRC product annotations
gene_ids_bhi <- unique(rownames(dstl_bhi_mq_dlfq))


# Save Pestis protein IDs only for use in filtering original FASTA 
pestis_IDs_bhi <- gene_ids_bhi[grepl("\\.peg\\.", gene_ids_bhi)]
fwrite(list(pestis_IDs_bhi),
       paste0("output/02_exploratory_data_analysis/", Sys.Date(), "_directLFQ_bvbrc_IDs.txt"))


# # Filter to retain only proteins present in at least 7 samples
# # i.e. 70% non-missing values in at least one group
nrow(dstl_bhi_mq_dlfq) # 1711 prots before filtering

dstl_bhi_mq_dlfq <- dstl_bhi_mq_dlfq[rowSums(dstl_bhi_mq_dlfq > 0, na.rm = TRUE) >=7,]
nrow(dstl_bhi_mq_dlfq) # 1579 after

## Normalisation ####
# Log2(intensity + 1)
dstl_bhi_mq_dlfq_log2 <- log2(dstl_bhi_mq_dlfq + 1)

# Cyclic LOESS normalisation of log2(expr + 1)
dstl_bhi_mq_dlfq_log2_cloess <- normalizeCyclicLoess(
  dstl_bhi_mq_dlfq_log2,
  iterations = 10,
  method = "fast"
) 


## PCA ####
# Check that sample order matches metadata, should return TRUE
identical(colnames(dstl_bhi_mq_dlfq), meta$sample_id)

# PCA
pca_dstl_bhi_mq_dlfq <- prcomp(
  t(dstl_bhi_mq_dlfq),
  scale = TRUE
)

# cLOESS
pca_dstl_bhi_mq_dlfq_cloess <- prcomp(
  t(dstl_bhi_mq_dlfq_log2_cloess),
  scale = FALSE
)

# Log2, no scaling
pca_dstl_bhi_mq_dlfq_log2 <- prcomp(
  t(log2(dstl_bhi_mq_dlfq + 1)),
  scale = FALSE
)


# PC scatterplots, not normalised
pca_dstl_bhi_mq_dlfq_pc1_pc2 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(1, 2)) +
  labs(fill = NULL)

# one wild prot (pest08) is very different from all others - along PC2

pca_dstl_bhi_mq_dlfq_pc1_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(1, 3)) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_pc2_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(2, 3)) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_pc1_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(1, 4)) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_pc3_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(3, 4)) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_pc5_pc6 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq, meta,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)

# PC scatterplots, log2(x+1)
pca_dstl_bhi_mq_dlfq_log2_pc1_pc2 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(1, 2)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc1_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(1, 3)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc2_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(2, 3)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc1_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(1, 4)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc3_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(3, 4)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc5_pc6 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)


# PC scatterplots, cLOESS
pca_dstl_bhi_mq_dlfq_cloess_pc1_pc2 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(1, 2)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_cloess_pc1_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(1, 3)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_cloess_pc2_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(2, 3)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_cloess_pc1_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(1, 4)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_cloess_pc3_pc4 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(3, 4)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_cloess_pc5_pc6 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_cloess, meta,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)

### Loadings ####
rownames(meta) <- meta$sample_id
# Recreate prcomp with FactoMineR
pcatools_dstl_bhi_mq_dlfq <- PCA(
  t(dstl_bhi_mq_dlfq),
  scale.unit = TRUE,
  graph = TRUE
)

pcatools_dstl_bhi_mq_dlfq_log2 <- PCA(
  t(log2(dstl_bhi_mq_dlfq + 1)),
  scale.unit = FALSE, # Scaling not needed
  graph = FALSE
)

# Scree plots
scree_dstl_bhi_mq_dlfq <- fviz_eig(pcatools_dstl_bhi_mq_dlfq, addlabels = T)
scree_dstl_bhi_mq_dlfq_log2 <- fviz_eig(pcatools_dstl_bhi_mq_dlfq_log2, addlabels = T)

# Loadings - top contributing variables
loadings_dstl_bhi_mq_dlfq <- fviz_pca_var(pcatools_dstl_bhi_mq_dlfq)
loadings_dstl_bhi_mq_dlfq_log2 <- fviz_pca_var(pcatools_dstl_bhi_mq_dlfq_log2)

# Loadings - contributions per PC
fviz_contrib(pcatools_dstl_bhi_mq_dlfq, choice = "var", axes = 1)
fviz_contrib(pcatools_dstl_bhi_mq_dlfq_log2, choice = "var", axes = 1)

# get loadings 
loadings_bhi <- pcatools_dstl_bhi_mq_dlfq$var$coord

# top for PC1: 
head(loadings_bhi[order(abs(loadings_bhi[,1]), decreasing = TRUE), ], 20)
# top for PC2:
head(loadings_bhi[order(abs(loadings_bhi[,2]), decreasing = TRUE), ], 20)

## Unique proteins ####
# Which proteins are unique to all samples from the same media group?

## Long form conversion function ####
longform_with_meta <- function(df, value_col, meta) {
  df |>
    as_tidytable(.keep_rownames = "prot_id") |>
    pivot_longer(cols = where(is.numeric),
                 names_to = "sample_id",
                 values_to = value_col) |>
    left_join(meta |> select(sample_id, group))
}

# Long forms 
dstl_bhi_mq_dlfq_long <- longform_with_meta(dstl_bhi_mq_dlfq, "dlfq", meta)
dstl_bhi_mq_dlfq_log2_long <- longform_with_meta(dstl_bhi_mq_dlfq_log2, "log2_dlfq", meta)
dstl_bhi_mq_dlfq_log2_cloess_long <- longform_with_meta(dstl_bhi_mq_dlfq_log2_cloess, "norm_dlfq", meta)

# Save 
saveRDS(dstl_bhi_mq_dlfq_log2_long, "proc/02_exploratory_data_analysis/dstl_bhi_mq_dlfq_log2_long.rds")

### Upset plots ####
# Identify proteins that are non-missing in all samples from a group
lgcl_all_detected_per_group_dstl_bhi_mq_dlfq <- dstl_bhi_mq_dlfq_long |> 
  summarise(all_detected = if_else(all(dlfq > 0), 1L, 0L),
            .by = c(prot_id, group)) |> 
  pivot_wider(names_from = group,
              values_from = all_detected)

upst_all_detected_per_group_dstl_bhi_mq_dlfq <- upset(
  lgcl_all_detected_per_group_dstl_bhi_mq_dlfq,
  nsets = length(unique(dstl_bhi_mq_dlfq_long$group))
)

############################################################################
# Explore missingness ####
# Whats the minimum detectable value of log2_dlfq? 
dstl_bhi_mq_dlfq_log2_long |> 
  filter(log2_dlfq != 0) |>
  pull(log2_dlfq) |>
  min()

# 18.24017

# To get a sense of the smallest observed dLFQ values, plot a histogram of the mean 
# log2(dLFQ + 1) values for each protein

# replace all zeros in matrix with NA
dstl_bhi_mq_dlfq_NA <- dstl_bhi_mq_dlfq
dstl_bhi_mq_dlfq_NA[dstl_bhi_mq_dlfq_NA == 0] <- NA

# save for use with NAguideR
write.csv(dstl_bhi_mq_dlfq_NA, file = "raw/dstl_bhi/txt/peptides.txt.protein_intensities.csv") 

# log transform 
dstl_bhi_mq_dlfq_NA_log2 <- log2(dstl_bhi_mq_dlfq_NA + 1)
saveRDS(dstl_bhi_mq_dlfq_NA_log2, "proc/02_exploratory_data_analysis/dstl_bhi_mq_dlfq_NA_log2.rds")

# cyclic LOESS
dstl_bhi_mq_dlfq_NA_log2_cloess <- normalizeCyclicLoess(
  dstl_bhi_mq_dlfq_NA_log2,
  iterations = 10,
  method = "fast"
) 

# calculate rowmeans 
mean_prot_vals <- dstl_bhi_mq_dlfq_NA_log2 |>
  as.data.frame() |>
  mutate(mean_prots = rowMeans(across(everything()), na.rm = TRUE))

ggplot(mean_prot_vals, aes(x = mean_prots)) +
  geom_histogram(binwidth = 0.2, fill = "steelblue", color = "white") +
  labs(x = "Mean log2(dLFQ)", y = "Number of proteins") +
  theme_minimal()

# find the min value for each protein
min_prot_vals <- dstl_bhi_mq_dlfq_NA_log2 |>
  as.data.frame() |>
  rowwise() |>
  mutate(row_min = min(across(everything()), na.rm = TRUE))

ggplot(min_prot_vals, aes(x=row_min)) +
  geom_histogram(binwidth = 0.2, fill = "steelblue", color = "white") +
  labs(x = "Minimum log2(dLFQ)", y = "Number of Proteins") +
  theme_minimal()

# Plot missingness across all samples 

# Count how many samples each protein was detected in
prot_detect_counts_all <- dstl_bhi_mq_dlfq_log2_long %>%
  group_by(prot_id) %>%
  summarise(num_samples_detected = sum(log2_dlfq != 0), .groups = "drop")

# Plot
ggplot(prot_detect_counts_all, aes(x = num_samples_detected)) +
  geom_histogram(binwidth = 1, fill = "#1f77b4", color = "white") +
  scale_x_continuous(breaks = seq(10,max(prot_detect_counts_all$num_samples_detected), by=1))+
  labs(
    x = "Number of samples where protein detected",
    y = "Number of proteins",
    title = "Protein detection frequency across samples"
  ) +
  theme_bw(base_size = 12)

# Plot missingness within groups 
prot_detect_counts_gp <- dstl_bhi_mq_dlfq_log2_long %>%
  group_by(prot_id, group) %>%
  summarise(num_samples_detected = sum(log2_dlfq != 0), .groups = "drop")

# Plot histogram
ggplot(prot_detect_counts_gp, aes(x = num_samples_detected)) +
  geom_histogram(binwidth = 1, fill = "#1f77b4", color = "white") +
  scale_x_continuous(breaks = seq(1, max(prot_detect_counts_gp$num_samples_detected), by = 1))+
  facet_wrap(~ group) +
  labs(
    x = "Number of samples where protein detected",
    y = "Number of proteins",
    title = "Protein detection frequency across samples"
  ) +
  theme_bw(base_size = 12)

# From the histograms above, it appears that the majority of proteins are detected 
# in all of at least one sample
# Plot a presence v absence binary heatmap of all proteins across each sample


## Plot missing data ####
### Data reformatting ####
# Create matrix of missingness as discrete variable
dstl_bhi_missing_mat_discrete <- apply(dstl_bhi_mq_dlfq_NA, 2, function(x) {
  if_else(is.na(x), 1L, 0L)
}
)

# Create matrix of missingness where abundance is retained as numeric, with
# log2 transformation
dstl_bhi_missing_mat_numeric <- apply(dstl_bhi_mq_dlfq_NA_log2, 2, function(x) {
  if_else(is.na(x), 0, x)
}
)

### Heatmaps ####
# Create heatmap annotation data frame
annotation_col <- meta %>%
  select(sample_id, group) %>%
  distinct() %>%
  tibble::column_to_rownames("sample_id")


# Create vector of divergent colour palette
col_palette_diverge <-  colorRampPalette(rev(brewer.pal(n = 7, name =
                                                          "RdBu")))(255)

# Plot heatmap of discrete missing values
# PDF
pheatmap::pheatmap(dstl_bhi_missing_mat_discrete,
                   color = c("black", "white"),
                   annotation_col = annotation_col,
                   show_rownames = FALSE,
                   legend_breaks = c(0, 1),
                   legend_labels = c("Detected", "Missing"),
                   border_color = NA#,
                   #filename = "output/02_exploratory_data_analysis/missingness_heatmap_discrete.pdf"
)

# Missingness strongly clusters by group

# Dstl CHL validation dataset ####

# Read in protein intensities from direct LFQ (dLFQ)
dstl_chl_mq_dlfq <- fread(
  "raw/dstl_chl/txt/peptides.txt.protein_intensities.tsv"
) |>
  as.matrix(rownames = "protein")


# Remove reference samples included as MS controls 
dstl_chl_mq_dlfq <- dstl_chl_mq_dlfq[, !colnames(dstl_chl_mq_dlfq) %in% c("SA_190822_YP_REF_01", "SA_190822_YP_REF_02")]

# Metadata
meta_dstl_chl <- read_xlsx("proc/01_qc/meta_dstl_chl_msdap.xlsx") |>
  select(-`...1`) |>
  # remove reference samples
  filter(!(group %in% c("Reference")))

# save 
saveRDS(meta_dstl_chl, "proc/02_exploratory_data_analysis/meta_dstl_chl.rds")

# Check all samples in meta are in dlfq table (and vice versa)
all(meta_dstl_chl$sample_id %in% colnames(dstl_chl_mq_dlfq))
all(colnames(dstl_chl_mq_dlfq) %in% meta_dstl_chl$sample_id)

# Reorder columns to match meta 
dstl_chl_mq_dlfq <- dstl_chl_mq_dlfq[, meta_dstl_chl$sample_id]

### Export gene IDs ####
# Extract IDs to match Uniprot gene names and BV-BRC product annotations
gene_ids_chl <- unique(rownames(dstl_chl_mq_dlfq))

# Save Pestis protein IDs only for use in filtering original FASTA 
pestis_IDs_chl <- gene_ids_chl[grepl("\\.peg\\.", gene_ids_chl)]
fwrite(list(pestis_IDs_chl),
       paste0("output/02_exploratory_data_analysis/", Sys.Date(), "_dstl_chl_directLFQ_bvbrc_IDs.txt"))

# Combine BHI and CHL pestis prot ids for extracting uniprot 
pestis_ids <- c(pestis_IDs_bhi, pestis_IDs_chl) |>
  unique()

fwrite(list(pestis_ids),
       paste0("output/02_exploratory_data_analysis/", Sys.Date(), "dstl_unique_bvbrc_IDs.txt"))

# # Filter to retain only proteins present in at least 7 samples
# # i.e. 70% non-missing values in at least one group
nrow(dstl_chl_mq_dlfq) # 1318 prots before filtering
dstl_chl_mq_dlfq <- dstl_chl_mq_dlfq[rowSums(dstl_chl_mq_dlfq > 0, na.rm = TRUE) >=7,]
nrow(dstl_chl_mq_dlfq) # 1182 after

# replace all zeros in matrix with NA - for calculations later on 
dstl_chl_mq_dlfq_NA <- dstl_chl_mq_dlfq
dstl_chl_mq_dlfq_NA[dstl_chl_mq_dlfq_NA == 0] <- NA

# log transform 
dstl_chl_mq_dlfq_NA_log2 <- log2(dstl_chl_mq_dlfq_NA + 1)
saveRDS(dstl_chl_mq_dlfq_NA_log2, "proc/02_exploratory_data_analysis/dstl_chl_mq_dlfq_NA_log2.rds")


## Normalisation ####
# Log2(intensity + 1)
dstl_chl_mq_dlfq_log2 <- log2(dstl_chl_mq_dlfq + 1)

# Cyclic LOESS normalisation of log2(expr + 1)
dstl_chl_mq_dlfq_log2_cloess <- normalizeCyclicLoess(
  dstl_bhi_mq_dlfq_log2,
  iterations = 10,
  method = "fast"
) 

## PCA ####
# Check that sample order matches metadata, should return TRUE
identical(colnames(dstl_chl_mq_dlfq), meta_dstl_chl$sample_id)

# PCA
pca_dstl_chl_mq_dlfq <- prcomp(
  t(dstl_chl_mq_dlfq),
  scale = TRUE
)

# cLOESS
pca_dstl_chl_mq_dlfq_cloess <- prcomp(
  t(dstl_chl_mq_dlfq_log2_cloess),
  scale = FALSE
)

# Log2, no scaling
pca_dstl_chl_mq_dlfq_log2 <- prcomp(
  t(log2(dstl_chl_mq_dlfq + 1)),
  scale = FALSE
)


# PC scatterplots, not normalised
pca_dstl_chl_mq_dlfq_pc1_pc2 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(1, 2)) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_pc1_pc3 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(1, 3)) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_pc2_pc3 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(2, 3)) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_pc1_pc4 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(1, 4)) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_pc3_pc4 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(3, 4)) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_pc5_pc6 <- pca_scatter(
  pca_dstl_chl_mq_dlfq, meta_dstl_chl,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)

# PC scatterplots, log2(x+1)
pca_dstl_chl_mq_dlfq_log2_pc1_pc2 <- pca_scatter(
  pca_dstl_chl_mq_dlfq_log2, meta_dstl_chl,
  group = "group", pc = c(1, 2)
) +
  labs(fill = NULL)

pca_dstl_bhi_mq_dlfq_log2_pc1_pc3 <- pca_scatter(
  pca_dstl_bhi_mq_dlfq_log2, meta,
  group = "group", pc = c(1, 3)
) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_log2_pc2_pc3 <- pca_scatter(
  pca_dstl_chl_mq_dlfq_log2, meta_dstl_chl,
  group = "group", pc = c(2, 3)
) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_log2_pc1_pc4 <- pca_scatter(
  pca_dstl_chl_mq_dlfq_log2, meta_dstl_chl,
  group = "group", pc = c(1, 4)
) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_log2_pc3_pc4 <- pca_scatter(
  pca_dstl_chl_mq_dlfq_log2, meta_dstl_chl,
  group = "group", pc = c(3, 4)
) +
  labs(fill = NULL)

pca_dstl_chl_mq_dlfq_log2_pc5_pc6 <- pca_scatter(
  pca_dstl_chl_mq_dlfq_log2, meta_dstl_chl,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)


### Loadings ####
# Recreate prcomp with FactorMineR
rownames(meta_dstl_chl) <- meta_dstl_chl$sample_id
pcatools_dstl_chl_mq_dlfq <- PCA(
  t(dstl_chl_mq_dlfq),
  scale.unit = TRUE,
  graph = FALSE
)

pcatools_dstl_chl_mq_dlfq_log2 <- PCA(
  t(log2(dstl_chl_mq_dlfq + 1)),
  scale.unit = FALSE, # Scaling not needed
  graph = FALSE
)

# Scree plots
scree_dstl_chl_mq_dlfq <- fviz_eig(pcatools_dstl_chl_mq_dlfq, addlabels = T)
scree_dstl_chl_mq_dlfq_log2 <- fviz_eig(pcatools_dstl_chl_mq_dlfq_log2, addlabels = T)

# Loadings - top contributing variables
loadings_dstl_chl_mq_dlfq <- fviz_pca_var(pcatools_dstl_chl_mq_dlfq)
loadings_dstl_chl_mq_dlfq_log2 <- fviz_pca_var(pcatools_dstl_chl_mq_dlfq_log2)

# Loadings - contributions per PC
fviz_contrib(pcatools_dstl_chl_mq_dlfq, choice = "var", axes = 1)
fviz_contrib(pcatools_dstl_chl_mq_dlfq_log2, choice = "var", axes = 1)

# get loadings 
loadings <- pcatools_dstl_chl_mq_dlfq$var$coord

# top for PC1: 
head(loadings[order(abs(loadings[,1]), decreasing = TRUE), ], 20)
# top for PC2:
head(loadings[order(abs(loadings[,2]), decreasing = TRUE), ], 20)

# Convert log2 norm to long format 
dstl_chl_mq_dlfq_log2_long <- longform_with_meta(dstl_chl_mq_dlfq_log2, "log2_dlfq", meta_dstl_chl)

saveRDS(dstl_chl_mq_dlfq_log2_long, "proc/02_exploratory_data_analysis/dstl_chl_mq_dlfq_log2_long.rds")


### Upset plots ####
# Identify proteins that are non-missing in all samples from a group
lgcl_all_detected_per_group_dstl_chl_mq_dlfq <- dstl_chl_mq_dlfq_log2_long |> 
  summarise(all_detected = if_else(all(log2_dlfq > 0), 1L, 0L),
            .by = c(prot_id, group)) |> 
  pivot_wider(names_from = group,
              values_from = all_detected)

upst_all_detected_per_group_dstl_chl_mq_dlfq <- upset(
  lgcl_all_detected_per_group_dstl_chl_mq_dlfq,
  nsets = length(unique(dstl_chl_mq_dlfq_log2_long$group))
)

# PXD002955 ######
# PNNL dataset 1
## Import data ####

# Protein intensities from direct LFQ (dLFQ)
brc_PXD002955_mq_dlfq <- fread(
  "raw/PXD002955/txt/peptides.txt.protein_intensities.tsv"
) |>
  as.matrix(rownames = "protein")

# Metadata
meta_PXD002955 <- read_xlsx("proc/01_qc/meta_msdap_pnnl_PXD002955.xlsx") |>
  select(-`...1`)


# Check all samples in meta are in dlfq table (and vice versa)
all(meta_PXD002955$sample_id %in% colnames(brc_PXD002955_mq_dlfq))
all(colnames(brc_PXD002955_mq_dlfq) %in% meta_PXD002955$sample_id) # FALSE, which differs?
setdiff(colnames(brc_PXD002955_mq_dlfq), meta_PXD002955$sample_id) 

# Yp1945_P00_A_B has no values other than 0, remove
brc_PXD002955_mq_dlfq <- brc_PXD002955_mq_dlfq[, setdiff(colnames(brc_PXD002955_mq_dlfq), "Yp1945_P00_A_B")]


# Reorder columns to match meta 
brc_PXD002955_mq_dlfq <- brc_PXD002955_mq_dlfq[, meta_PXD002955$sample_id]

# Save gene IDs
gene_ids <- unique(rownames(brc_PXD002955_mq_dlfq))

# fwrite(list(gene_ids),
# paste0("output/02_exploratory_data_analysis/", Sys.Date(), "_directLFQ_bvbrc_PXD002955_IDs.txt"))


# # Filter to retain only proteins present in at least 70% samples
# # i.e. 70% non-missing values in at least one group
# Calculate how many lab and how many wild samples 
nrow(meta_PXD002955[group == "Wildtype"]) # 51
nrow(meta_PXD002955[group == "Lab"]) # 36

# Choose 26 (~70% of 36 (lab samples))
nrow(brc_PXD002955_mq_dlfq) # 1054 prots before filtering
brc_PXD002955_mq_dlfq <- brc_PXD002955_mq_dlfq[rowSums(brc_PXD002955_mq_dlfq > 0, na.rm = TRUE) >=26,]
nrow(brc_PXD002955_mq_dlfq) # 696 after

## Normalisation ####

# Log2(intensity + 1)
brc_PXD002955_mq_dlfq_log2 <- log2(brc_PXD002955_mq_dlfq + 1)

## Explore technical replicates ####

# Pairwise correlations between technical replicates 
# Wild 
# PXD002955_wild_meta <- meta_PXD002955 |>
#   filter(group == "Wildtype")
# 
# for (replicate in unique(PXD002955_wild_meta$bio_rep)) {
#   
#   reps <- PXD002955_wild_meta$sample_id[PXD002955_wild_meta$bio_rep == replicate]
#   pairs <- combn(reps, 2, simplify = FALSE)
#   
#   scatter_list <- lapply(pairs, function(pair){
#     
#     df <- data.frame(x = brc_PXD002955_mq_dlfq_log2[, pair[1]],
#                      y = brc_PXD002955_mq_dlfq_log2[, pair[2]])
# 
#     
#     ggplot(df, aes(x,y))+
#       geom_point(alpha = 0.3) +
#       geom_abline(slope = 1, intercept = 0, colour = "red") +
#       labs(x = pair[1], y = pair[2])+
#       theme_bw(base_size = 10)
#   })
#   
#   # boxplot of all replicates for this biorep 
#   long_df <- brc_PXD002955_mq_dlfq_log2 |>
#     as.data.frame() |>
#     tibble::rownames_to_column("protein") |>
#     pivot_longer(-protein, names_to = "sample_id", values_to = "log2_dlfq") |>
#     left_join(meta_PXD002955, by = "sample_id") |>
#     filter(bio_rep == replicate)
#   
#   boxplot_p <- ggplot(long_df, aes(x = factor(tech_rep), y = log2_dlfq)) +
#     geom_boxplot(outlier.shape = NA) +
#     labs(title = paste("Biorep", replicate), x = "Technical replicate",
#          y = "Log2 dLFQ") +
#     theme_bw(base_size = 12)
#    
# 
#   final_plot <- wrap_plots(c(scatter_list, list(boxplot_p)), ncol = 6, nrow = 7)
#   print(final_plot)
# }

# Lab
PXD002955_lab_meta <- meta_PXD002955 |>
  filter(group == "Lab")

# for (replicate in unique(PXD002955_lab_meta$bio_rep)) {
#   
#   reps <- PXD002955_lab_meta$sample_id[PXD002955_lab_meta$bio_rep == replicate]
#   pairs <- combn(reps, 2, simplify = FALSE)
#   
#   scatter_list <- lapply(pairs, function(pair){
#     
#     df <- data.frame(x = brc_PXD002955_mq_dlfq_log2[, pair[1]],
#                      y = brc_PXD002955_mq_dlfq_log2[, pair[2]])
#     
#     
#     ggplot(df, aes(x,y))+
#       geom_point(alpha = 0.3) +
#       geom_abline(slope = 1, intercept = 0, colour = "red") +
#       labs(x = pair[1], y = pair[2])+
#       theme_bw(base_size = 10)
#   })
#   
#   # boxplot of all replicates for this biorep 
#   long_df <- brc_PXD002955_mq_dlfq_log2 |>
#     as.data.frame() |>
#     tibble::rownames_to_column("protein") |>
#     pivot_longer(-protein, names_to = "sample_id", values_to = "log2_dlfq") |>
#     left_join(meta_PXD002955, by = "sample_id") |>
#     filter(bio_rep == replicate)
#   
#   boxplot_p <- ggplot(long_df, aes(x = factor(tech_rep), y = log2_dlfq)) +
#     geom_boxplot() +
#     labs(title = paste("Biorep", replicate), x = "Technical replicate",
#          y = "Log2 dLFQ") +
#     theme_bw(base_size = 12)
#   
#   
#   final_plot <- wrap_plots(c(scatter_list, list(boxplot_p)), ncol = 2, nrow = 2)
#   print(final_plot)
# }



## PCA ####
# Check that sample order matches metadata, should return TRUE
identical(colnames(brc_PXD002955_mq_dlfq), meta_PXD002955$sample_id)

# PCA
pca_brc_PXD002955_mq_dlfq <- prcomp(
  t(brc_PXD002955_mq_dlfq),
  scale = TRUE
)


# Log2, no scaling
pca_brc_PXD002955_mq_dlfq_log2 <- prcomp(
  t(log2(brc_PXD002955_mq_dlfq + 1)),
  scale = FALSE
)



###
# Investigate batches within groups:: 
# Extract scores
pc_df <- as.data.frame(pca_brc_PXD002955_mq_dlfq_log2$x[,])
pc_df$sample <- rownames(pc_df)

# Combine with metadata
pc_df <- merge(pc_df, meta_PXD002955, by.x = "sample", by.y = "sample_id")  # adjust join key as needed


# Plot
#   scale_colour_viridis(discrete = TRUE, option = "H") <- alternative palette 
ggplot(pc_df, aes(x = PC1, y = PC2, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC1", y = "PC2", colour = "Biological replicate", shape = "Group") +
  theme_minimal()

ggplot(pc_df, aes(x = PC2, y = PC3, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC2", y = "PC3", colour = "Biological replicate", shape = "Group") +
  theme_minimal()

ggplot(pc_df, aes(x = PC1, y = PC3, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC2", y = "PC3", colour = "Biological replicate", shape = "Group") +
  theme_minimal()


### PLot to see separation between lab and wild 
# PC scatterplots, not normalised
pca_brc_PXD002955_mq_dlfq_pc1_pc2 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq, meta_PXD002955,
  group = "group",
  pc = c(1, 2)) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_pc1_pc3 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq, meta_PXD002955,
  group = "group", pc = c(1, 3)) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_pc2_pc3 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq, meta_PXD002955,
  group = "group", pc = c(2, 3)) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_pc1_pc4 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq, meta_PXD002955,
  group = "group", pc = c(1, 4)) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_pc3_pc4 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq, meta_PXD002955,
  group = "group", pc = c(3, 4)) +
  labs(fill = NULL)


# PC scatterplots, log2(x+1)
pca_brc_PXD002955_mq_dlfq_log2_pc1_pc2 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(1, 2)
) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_log2_pc1_pc3 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(1, 3)
) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_log2_pc2_pc3 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(2, 3)
) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_log2_pc1_pc4 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(1, 4)
) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_log2_pc3_pc4 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(3, 4)
) +
  labs(fill = NULL)

pca_brc_PXD002955_mq_dlfq_log2_pc5_pc6 <- pca_scatter(
  pca_brc_PXD002955_mq_dlfq_log2, meta_PXD002955,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)



# ### Loadings ####
# # Recreate prcomp 
# rownames(meta_PXD002955) <- meta_PXD002955$sample_id
# pcatools_brc_PXD002955 <- pca(
#   brc_PXD002955_mq_dlfq,
#   metadata = meta_PXD002955,
#   scale = TRUE,
#   removeVar = 0
# )
# 
# pcatools_brc_PXD002955_mq_dlfq_log2 <- pca(
#   log2(brc_PXD002955_mq_dlfq + 1),
#   metadata = meta_PXD002955,
#   scale = FALSE, # Scaling not needed
#   removeVar = 0
# )
# 
# # Scree plots
# scree_brc_PXD002955_mq_dlfq <- screeplot(
#    pcatools_brc_PXD002955,
#   components = 1:20
# )
# 
# scree_brc_PXD002955_mq_dlfq_log2 <- screeplot(
#   pcatools_brc_PXD002955_mq_dlfq_log2,
#   components = 1:20
# )
# 
# # Loadings
# loadings_brc_PXD002955_mq_dlfq <- plotloadings(
#   pcatools_brc_PXD002955,
#   components = getComponents(pcatools_brc_PXD002955, seq_len(6))
# )
# 
# loadings_brc_PXD002955_mq_dlfq_log2 <- plotloadings(
#   pcatools_brc_PXD002955_mq_dlfq_log2,
#   components = getComponents(pcatools_brc_PXD002955_mq_dlfq_log2,
#                              seq_len(6)
#   )
# )


# Convert to long format

brc_PXD002955_mq_dlfq_long <- longform_with_meta(brc_PXD002955_mq_dlfq, "dlfq", meta_PXD002955)
brc_PXD002955_mq_dlfq_log2_long <- longform_with_meta(brc_PXD002955_mq_dlfq_log2, "log2_dlfq", meta_PXD002955)



### Upset plots ####
# Identify proteins that are non-missing in all samples from a group
lgcl_all_detected_per_group_brc_PXD002955_mq_dlfq <- brc_PXD002955_mq_dlfq_long |> 
  summarise(all_detected = if_else(all(dlfq > 0), 1L, 0L),
            .by = c(prot_id, group)) |> 
  pivot_wider(names_from = group,
              values_from = all_detected)

upst_all_detected_per_group_brc_PXD002955_mq_dlfq <- upset(
  lgcl_all_detected_per_group_brc_PXD002955_mq_dlfq,
  nsets = length(unique(brc_PXD002955_mq_dlfq_long$group))
)

# Count how many samples each protein was detected in
prot_detect_counts <- brc_PXD002955_mq_dlfq_log2_long %>%
  group_by(prot_id) %>%
  summarise(num_samples_detected = sum(log2_dlfq != 0), .groups = "drop")

# Plot histogram
ggplot(prot_detect_counts, aes(x = num_samples_detected)) +
  geom_histogram(binwidth = 1, fill = "#1f77b4", color = "white") +
  # facet_wrap(~ group) +
  labs(
    x = "Number of samples where protein detected",
    y = "Number of proteins",
    title = "Protein detection frequency across samples"
  ) +
  theme_bw(base_size = 12)


# PXD002961 ######
# PNNL dataset 2
## Import data ####

# Protein intensities from direct LFQ (dLFQ)
brc_PXD002961_mq_dlfq <- fread(
  "raw/PXD002961/txt/peptides.txt.protein_intensities.tsv"
) |>
  as.matrix(rownames = "protein")


# Metadata
meta_PXD002961 <- read_xlsx("proc/01_qc/meta_msdap_pnnl_PXD002961.xlsx") |>
  select(-`...1`)


# Check all samples in meta are in dlfq table (and vice versa)
all(meta_PXD002961$sample_id %in% colnames(brc_PXD002961_mq_dlfq))
all(colnames(brc_PXD002961_mq_dlfq) %in% meta_PXD002961$sample_id) 

# Reorder columns to match meta 
brc_PXD002961_mq_dlfq <- brc_PXD002961_mq_dlfq[, meta_PXD002961$sample_id]

# Save gene IDs
gene_ids <- unique(rownames(brc_PXD002961_mq_dlfq))

# fwrite(list(gene_ids),
# paste0("output/02_exploratory_data_analysis/", Sys.Date(), "_directLFQ_bvbrc_PXD002961_IDs.txt"))

## Filter to protein detection of >70% in at least on sample 
# Calculate how many lab and how many wild samples 
nrow(meta_PXD002961[group == "Wildtype"]) # 48
nrow(meta_PXD002961[group == "Lab"]) # 33

## !! will need to decide how to filter 70% 
# Choose 24 (~70% of 33 (lab samples))
nrow(brc_PXD002961_mq_dlfq) # 1048 prots before filtering
brc_PXD002961_mq_dlfq <- brc_PXD002961_mq_dlfq[rowSums(brc_PXD002961_mq_dlfq > 0, na.rm = TRUE) >=24,]
nrow(brc_PXD002961_mq_dlfq) # 694 after

## Normalisation ####

# Log2(intensity + 1)
brc_PXD002961_mq_dlfq_log2 <- log2(brc_PXD002961_mq_dlfq + 1)


## PCA ####
# Check that sample order matches metadata, should return TRUE
identical(colnames(brc_PXD002961_mq_dlfq), meta_PXD002961$sample_id)

# PCA
pca_brc_PXD002961_mq_dlfq <- prcomp(
  t(brc_PXD002961_mq_dlfq),
  scale = TRUE
)

# Log2, no scaling
pca_brc_PXD002961_mq_dlfq_log2 <- prcomp(
  t(log2(brc_PXD002961_mq_dlfq + 1)),
  scale = FALSE
)

# PC scatterplots, not normalised
pca_brc_PXD002961_mq_dlfq_pc1_pc2 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group",
  pc = c(1, 2)) +
  labs(fill = NULL)

###
# Investigate batches within groups:: 
# Extract scores
pc_df <- as.data.frame(pca_brc_PXD002961_mq_dlfq_log2$x[ , ])
pc_df$sample <- rownames(pc_df)

# Combine with metadata
pc_df <- merge(pc_df, meta_PXD002961, by.x = "sample", by.y = "sample_id")  # adjust join key as needed

# Plot
ggplot(pc_df, aes(x = PC1, y = PC2, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC1", y = "PC2", colour = "Biological replicate", shape = "Group") +
  theme_minimal()

ggplot(pc_df, aes(x = PC2, y = PC3, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC2", y = "PC3", colour = "Biological replicate", shape = "Group") +
  theme_minimal()

ggplot(pc_df, aes(x = PC1, y = PC3, colour = factor(bio_rep), shape = group)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_brewer(palette = "Paired") +
  labs(x = "PC2", y = "PC3", colour = "Biological replicate", shape = "Group") +
  theme_minimal()


pca_brc_PXD002961_mq_dlfq_pc1_pc3 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group", pc = c(1, 3)) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_pc2_pc3 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group", pc = c(2, 3)) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_pc1_pc4 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group", pc = c(1, 4)) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_pc3_pc4 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group", pc = c(3, 4)) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_pc5_pc6 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq, meta_PXD002961,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)

# PC scatterplots, log2(x+1)
pca_brc_PXD002961_mq_dlfq_log2_pc1_pc2 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(1, 2)
) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_log2_pc1_pc3 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(1, 3)
) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_log2_pc2_pc3 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(2, 3)
) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_log2_pc1_pc4 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(1, 4)
) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_log2_pc3_pc4 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(3, 4)
) +
  labs(fill = NULL)

pca_brc_PXD002961_mq_dlfq_log2_pc5_pc6 <- pca_scatter(
  pca_brc_PXD002961_mq_dlfq_log2, meta_PXD002961,
  group = "group", pc = c(5, 6)
) +
  labs(fill = NULL)


# Convert to long format
brc_PXD002961_mq_dlfq_long <- longform_with_meta(brc_PXD002961_mq_dlfq, "dlfq", meta_PXD002961)
brc_PXD002961_mq_dlfq_log2_long <- longform_with_meta(brc_PXD002961_mq_dlfq_log2, "log2_dlfq", meta_PXD002961)

### Upset plots ####
# Identify proteins that are non-missing in all samples from a group
lgcl_all_detected_per_group_brc_PXD002961_mq_dlfq <- brc_PXD002961_mq_dlfq_long |> 
  summarise(all_detected = if_else(all(dlfq > 0), 1L, 0L),
            .by = c(prot_id, group)) |> 
  pivot_wider(names_from = group,
              values_from = all_detected)

upst_all_detected_per_group_brc_PXD002961_mq_dlfq <- upset(
  lgcl_all_detected_per_group_brc_PXD002961_mq_dlfq,
  nsets = length(unique(brc_PXD002961_mq_dlfq_long$group))
)




## Save environment ####
save.image("output/02_exploratory_data_analysis/environment.RData")

