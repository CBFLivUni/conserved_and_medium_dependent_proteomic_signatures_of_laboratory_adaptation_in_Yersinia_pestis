## Set up ####
library(tidytable)
library(ggplot2)
library(readxl)
library(limma)
library(conflicted)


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


# # Filter to retain only proteins present in at least 7 samples
# # i.e. 70% non-missing values in at least one group
nrow(dstl_bhi_mq_dlfq) # 1711 prots before filtering

dstl_bhi_mq_dlfq <- dstl_bhi_mq_dlfq[rowSums(dstl_bhi_mq_dlfq > 0, na.rm = TRUE) >=7,]
nrow(dstl_bhi_mq_dlfq) # 1579 after

## Normalisation ####
# Log2(intensity + 1)
dstl_bhi_mq_dlfq_log2 <- log2(dstl_bhi_mq_dlfq + 1)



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

# Save 
saveRDS(dstl_bhi_mq_dlfq_log2_long, "proc/02_exploratory_data_analysis/dstl_bhi_mq_dlfq_log2_long.rds")

# replace all zeros in matrix with NA
dstl_bhi_mq_dlfq_NA <- dstl_bhi_mq_dlfq
dstl_bhi_mq_dlfq_NA[dstl_bhi_mq_dlfq_NA == 0] <- NA

# log transform 
dstl_bhi_mq_dlfq_NA_log2 <- log2(dstl_bhi_mq_dlfq_NA + 1)
saveRDS(dstl_bhi_mq_dlfq_NA_log2, "proc/02_exploratory_data_analysis/dstl_bhi_mq_dlfq_NA_log2.rds")

# cyclic LOESS
dstl_bhi_mq_dlfq_NA_log2_cloess <- normalizeCyclicLoess(
  dstl_bhi_mq_dlfq_NA_log2,
  iterations = 10,
  method = "fast"
) 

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


# Convert log2 norm to long format 
dstl_chl_mq_dlfq_log2_long <- longform_with_meta(dstl_chl_mq_dlfq_log2, "log2_dlfq", meta_dstl_chl)

saveRDS(dstl_chl_mq_dlfq_log2_long, "proc/02_exploratory_data_analysis/dstl_chl_mq_dlfq_log2_long.rds")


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

# Convert to long format

brc_PXD002955_mq_dlfq_long <- longform_with_meta(brc_PXD002955_mq_dlfq, "dlfq", meta_PXD002955)
brc_PXD002955_mq_dlfq_log2_long <- longform_with_meta(brc_PXD002955_mq_dlfq_log2, "log2_dlfq", meta_PXD002955)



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


# Convert to long format
brc_PXD002961_mq_dlfq_long <- longform_with_meta(brc_PXD002961_mq_dlfq, "dlfq", meta_PXD002961)
brc_PXD002961_mq_dlfq_log2_long <- longform_with_meta(brc_PXD002961_mq_dlfq_log2, "log2_dlfq", meta_PXD002961)

## Save environment ####
save.image("output/02_exploratory_data_analysis/environment.RData")

