## Set up ####
library(msdap)
library(xlsx)
library(janitor)
library(stringr)
library(dplyr)

## Process data 
## Load maxquant output 
## Dstl validation set - BHI broth - mapped to CO92

mq_dstl_bhi <- import_dataset_maxquant_evidencetxt(
  "raw/dstl_bhi/txt"
)

### Import and restructure metadata for msdap
meta <- read.csv("raw/dstl_bhi/pestis_val_sample_metadata.csv") |>
  clean_names()

meta_msdap <- data.frame(sample_id = unique(mq_dstl_bhi$peptides$sample_id)) |>
  mutate(shortname = sub("^[^_]+_", "", sample_id)) |>
  left_join(meta, by = c("shortname" = "sample")) |>
  mutate(shortname = str_to_lower(shortname))

# Export as Excel sheet for use by msdap
if(!file.exists("proc/01_qc")){
  dir.create("proc/01_qc")
}

write.xlsx(meta_msdap,
           file = "proc/01_qc/meta_msdap.xlsx")

# add metadata to MQ data 
mq_dstl_bhi <- import_sample_metadata(mq_dstl_bhi, "proc/01_qc/meta_msdap.xlsx")

## Run MSdap QC only
mq_dstl_bhi <- analysis_quickstart(mq_dstl_bhi,
                                   filter_min_quant = 3,
                                   filter_fraction_quant = 0.75,
                                   filter_min_peptide_per_prot = 1,
                                   norm_algorithm = c("loess"),
                                   pca_sample_labels = "shortname",
                                   var_explained_sample_metadata = "group",
                                   output_dir = "output/01_qc/msdap_dstl_bhi_mq")

####################
## Dstl validation set 2 - CHL broth - mapped to CO92
mq_dstl_chl <- import_dataset_maxquant_evidencetxt(
  "raw/dstl_chl/txt"
)

# Import and restructure sample info for msdap
meta_dstl_chl <- read.csv("raw/dstl_chl/dstl_chl_sampleinfo.csv") |>
  clean_names()

meta_dstl_chl_msdap <- data.frame(sample_id = unique(mq_dstl_chl$peptides$sample_id)) |>
  mutate(shortname = sub("SA_190822_", "", sample_id)) |>
  left_join(meta_dstl_chl, by = c("shortname" = "sample")) 

# Export as Excel sheet for use by msdap
write.xlsx(meta_dstl_chl_msdap,
           file = "proc/01_qc/meta_dstl_chl_msdap.xlsx")

# add metadata to MQ data 
mq_dstl_chl <- import_sample_metadata(mq_dstl_chl, "proc/01_qc/meta_dstl_chl_msdap.xlsx")

## Run MSdap QC only
mq_dstl_chl <- analysis_quickstart(mq_dstl_chl,
                                   filter_min_quant = 3,
                                   filter_fraction_quant = 0.75,
                                   filter_min_peptide_per_prot = 1,
                                   norm_algorithm = c("loess"),
                                   pca_sample_labels = "shortname",
                                   var_explained_sample_metadata = "group",
                                   output_dir = "output/01_qc/msdap_dstl_chl_mq")



####################
## PNNL Dataset 1 - PXD002955 - BHI grown 
mq_pnnl_PXD002955 <- import_dataset_maxquant_evidencetxt("raw/PXD002955/txt/")

## metadata is not readily available for this dataset, create metadata, assuming 
# "L**_P60" equals lab and "P00_" equals wild (zero passages)
#

meta_msdap_pnnl_PXD002955 <- data.frame(sample_id = unique(mq_pnnl_PXD002955$peptides$sample_id)) |>
  mutate(shortname = sub("Yp1945_", "", sample_id),
         group = case_when(
           str_detect(sample_id, "P00") ~ "Wildtype",
           TRUE ~ "Lab"
         ))

# Add biological and technical replicate columns  
meta_msdap_pnnl_PXD002955 <- meta_msdap_pnnl_PXD002955 |>
  mutate(
    bio_rep = case_when(
      str_detect(shortname, "^L\\d{2}") ~ str_extract(shortname, "L\\d{2}") |> str_remove("L") |> as.integer(),
      str_detect(shortname, "^P00_[A-Z]") ~ str_extract(shortname, "^P00_[A-Z]") |> str_remove("P00_") |> match(LETTERS) + 10,
      str_detect(shortname, "^P00_\\d") ~ str_extract(shortname, "^P00_(\\d+)") |> str_remove("P00_") |> as.integer(),
      TRUE ~ NA_integer_
      
    ),
    
    # Extract tech rep
    tech_rep = str_extract(shortname, "[A-Z]$") |> match(LETTERS),
    
    # combine into replicate ID
    replicate_id = paste0("B", bio_rep, "T", tech_rep)
    )

# Export metadata to excel for use by msdap
write.xlsx(meta_msdap_pnnl_PXD002955,
           file = "proc/01_qc/meta_msdap_pnnl_PXD002955.xlsx")
# add metadata to MQ data 
mq_pnnl_PXD002955 <- import_sample_metadata(mq_pnnl_PXD002955, "proc/01_qc/meta_msdap_pnnl_PXD002955.xlsx")

## Run MSdap QC only
mq_pnnl_PXD002955 <- analysis_quickstart(mq_pnnl_PXD002955,
                                   filter_min_quant = 3,
                                   filter_fraction_quant = 0.75,
                                   filter_min_peptide_per_prot = 1,
                                   norm_algorithm = c("loess"),
                                   pca_sample_labels = "shortname",
                                   var_explained_sample_metadata = "group",
                                   output_dir = "output/01_qc/msdap_mq_pnnl_PXD002955")

###############
#  PNNL Dataset 2 - PXD002961 - BHI grown? Different pestis strain 

mq_pnnl_PXD002961 <- import_dataset_maxquant_evidencetxt("raw/PXD002961/txt/")

## metadata is not readily available for this dataset, create metadata, assuming 
# "L**_P60" equals lab and "P00_" equals wild (zero passages)
#

meta_msdap_pnnl_PXD002961 <- data.frame(sample_id = unique(mq_pnnl_PXD002961$peptides$sample_id)) |>
  mutate(shortname = sub("Yp2126_", "", sample_id),
         group = case_when(
           str_detect(sample_id, "P00") ~ "Wildtype",
           TRUE ~ "Lab"
         ))

# Add biological and technical replicate columns  
meta_msdap_pnnl_PXD002961 <- meta_msdap_pnnl_PXD002961 |>
  mutate(
    bio_rep = case_when(
      str_detect(shortname, "^L\\d{2}") ~ str_extract(shortname, "L\\d{2}") |> str_remove("L") |> as.integer(),
      str_detect(shortname, "^P00_[A-Z]") ~ str_extract(shortname, "^P00_[A-Z]") |> str_remove("P00_") |> match(LETTERS) + 10,
      str_detect(shortname, "^P00_\\d") ~ str_extract(shortname, "^P00_(\\d+)") |> str_remove("P00_") |> as.integer(),
      TRUE ~ NA_integer_
      
    ),
    
    # Extract tech rep
    tech_rep = str_extract(shortname, "[A-Z]$") |> match(LETTERS),
    
    # combine into replicate ID
    replicate_id = paste0("B", bio_rep, "T", tech_rep)
  )

# Export metadata to excel for use by msdap
write.xlsx(meta_msdap_pnnl_PXD002961,
           file = "proc/01_qc/meta_msdap_pnnl_PXD002961.xlsx")
# add metadata to MQ data 
mq_pnnl_PXD002961 <- import_sample_metadata(mq_pnnl_PXD002961, "proc/01_qc/meta_msdap_pnnl_PXD002961.xlsx")

## Run MSdap QC only
mq_pnnl_PXD002961 <- analysis_quickstart(mq_pnnl_PXD002961,
                                         filter_min_quant = 3,
                                         filter_fraction_quant = 0.75,
                                         filter_min_peptide_per_prot = 1,
                                         norm_algorithm = c("loess"),
                                         pca_sample_labels = "shortname",
                                         var_explained_sample_metadata = "group",
                                         output_dir = "output/01_qc/msdap_mq_pnnl_PXD002961")

