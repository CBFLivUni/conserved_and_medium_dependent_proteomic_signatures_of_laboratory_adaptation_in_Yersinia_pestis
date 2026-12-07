## Clear environment
rm(list = ls())

## Set up ####
library(tidytable)
library(ggplot2)
library(janitor)
library(conflicted)
library(fgsea)
library(GO.db)
library(progress)
library(writexl)
library(stringr)
library(httr)
library(jsonlite)

# Resolve conflicts 
conflicts_prefer(tidytable::filter)
conflicts_prefer(tidytable::`%in%`)
conflicts_prefer(tidytable::select)
conflicts_prefer(tidytable::rename)
conflicts_prefer(tidytable::map)
conflicts_prefer(base::intersect)
conflicts_prefer(base::setdiff)
conflicts_prefer(base::union)

# Import useful functions and dataframes
source("code/00_functions.R")
source("code/00_settings.R") # simulated_data flag
load("output/04_differential_abundance/environment.RData")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/06_functional_enrichment/plots",
            "proc/06_functional_enrichment")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

###############################################################################
# Set significance filter for GSEA 
# Real data: padj < 0.1. Simulated data found nothing at that threshold, so it 
# uses the nominal p-value instead. 'simulated_data' is set in code/00_settings.R

# Set lookup thresholds depending on dataset
sig_col <- if (simulated_data) "pval" else "padj"
sig_cut <- if(simulated_data) 0.2 else 0.1

###############################################################################
# 01. Build Master Annotation Database (run once) 
###############################################################################
# Make master list of all genes detected in either Dstl BHI or CHL
# filter to detected in BHI or CHL 
genes_list_either <- c(gene_ids_bhi, gene_ids_chl) |>
  unique()

# ---- BV-BRC features
bvbrc_features <- read.csv("raw/annotation/BVBRC_genome_feature.csv") |>
  clean_names() |>
  select(brc_id, gene_symbol, product, go) |>
  filter(brc_id %in% genes_list_either)

bvbrc_pw <- read.csv("raw/annotation/BVBRC_pathways_genes.csv") |>
  clean_names() |>
  select(brc_id, pathway_name)

bvbrc_features <- left_join(bvbrc_features, bvbrc_pw, by = "brc_id")

# ---- UniProt features
uniprot_features <- read.csv("../python/proc/ypestis_dlfq_bvbrc_to_uniprot_annotations.tsv",
                             sep = "\t") |>
  clean_names() |>
  select(query_id, uni_prot_id, go_accessions, kegg_pathways) |>
  rename(brc_id = query_id)

# ---- Combined annotation master table
annotations_master <- full_join(bvbrc_features, uniprot_features, by = "brc_id")

saveRDS(annotations_master, "proc/06_functional_enrichment/annotations_master.rds")

###############################################################################
# 02. Prepare GO Gene Sets (run once)
###############################################################################

# There are far more GO identifiers in the uniprot annotation than BV-BRC
# -> Use Uniprot GO annotations only 

# Build master df of all uniprot go accessions for every protein
# detected in either BHI or CHL
go_df_master <- annotations_master |>
  drop_na(go_accessions) |>
  filter(go_accessions != "") |>
  separate_longer_delim(go_accessions, ", ") |>
  select(go_accessions, brc_id) |>
  distinct()

# Expand to include ancestors
if (file.exists("proc/06_functional_enrichment/uniprot_go_with_ancestors.rds")) {
  go_with_ancestors <- readRDS("proc/06_functional_enrichment/uniprot_go_with_ancestors.rds")
} else {
  
  go_with_ancestors <- go_df_master |>
    rowwise() |>
    mutate(all_terms = list(unique(c(go_accessions, get_all_ancestors(go_accessions))))) |>
    ungroup() |>
    select(brc_id, all_terms) |>
    unnest(all_terms) |>
    rename(go_id = all_terms)
  
  saveRDS(go_with_ancestors, "proc/06_functional_enrichment/uniprot_go_with_ancestors.rds")
}

# Pull all unique go accessions 
go_with_ancestors_unique <- go_with_ancestors |>
  select(go_id) |>
  unique() |>
  pull(go_id)

# Retrieve GO labels 
if (file.exists("proc/06_functional_enrichment/go_labels_master.rds")) {
  go_labels_master <- readRDS("proc/06_functional_enrichment/go_labels_master.rds")
} else {
  go_labels_master <- fetch_go_labels(go_with_ancestors_unique, pause_sec = 0.2) 
  saveRDS(go_labels_master, "proc/06_functional_enrichment/go_labels_master.rds")
  
}

# Convert named list of accessions to dataframe 
go_labels_master_df <- go_labels_master |> 
  enframe(name = "go_accessions", value = "go_name") |>
  drop_na()

# Create GO - protein mapping table 
go_master_map <- go_with_ancestors |>
  group_by(go_id) |>
  summarise(proteins = list(unique(brc_id)), .groups = "drop")

# Merge in labels 
go_master_db <- go_master_map |>
  left_join(go_labels_master_df, by = c("go_id" = "go_accessions")) |>
  select(go_id, go_name, proteins)


# Save finalised db
saveRDS(go_master_db, "proc/06_functional_enrichment/go_acc_names_prots_master_db.rds")

###############################################################################
# 03a. FGSEA Dstl BHI
###############################################################################
set.seed(123)

# Pull all relevant proteins and GO terms from GO_master_db 
go_bhi <- go_master_db |>
  mutate(proteins = map(proteins, ~ intersect(.x, gene_ids_bhi))) |>
  filter(lengths(proteins) > 0)


## Summary ##
go_bhi_list <- go_bhi |>
  select(go_name, proteins) |>
  filter(!is.na(go_name), !startsWith(go_name, "obsolete")) |>
  tibble::deframe()

## FGSEA ####
# produce ranked list 
bhi_lab_vs_wild_ranked <- lab_vs_wild_mp_da |>
  select(prot_id, t) |>
  distinct() |>
  arrange(desc(t)) |>
  tibble::deframe()

# perform FGSEA
# - filter out singletons and very high level terms 
#   with minSize and maxSize
fgsea_GO_bhi_lab_vs_wild <- fgsea(pathways = go_bhi_list,
                                  stats = bhi_lab_vs_wild_ranked,
                                  minSize = 10,
                                  eps = 0.0,
                                  maxSize = 300,
                                  nPermSimple = 10000
)

# Quick check: are positive and negative FCs hugely unblanaced? 
nrow(lab_vs_wild_mp_da[logFC>0]) #904
nrow(lab_vs_wild_mp_da[logFC<0]) #675

# Save full list 
# leadingEdge is a list column, which write_xlsx cannot write: collapse to text
write_xlsx(fgsea_GO_bhi_lab_vs_wild |>
             mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ",")),
           "output/06_functional_enrichment/GO_bhi_gsea_res.xlsx")
saveRDS(fgsea_GO_bhi_lab_vs_wild, "output/06_functional_enrichment/fgsea_GO_bhi_lab_vs_wild.rds")

# How many significant terms? 
nrow(fgsea_GO_bhi_lab_vs_wild[get(sig_col) < sig_cut]) 

# Collapse significant pathways to reduce redundancy   
collapsedPathways <- collapsePathways(fgsea_GO_bhi_lab_vs_wild[order(pval)][get(sig_col) < sig_cut], 
                                      go_bhi_list, bhi_lab_vs_wild_ranked)
# Extract collapsed pathways
mainPathwaysBHI <- fgsea_GO_bhi_lab_vs_wild[pathway %in% collapsedPathways$mainPathways][
  order(-NES), pathway]

###############################################################################
# 03b. FGSEA Dstl CHL
###############################################################################

# Pull all relevant proteins and GO terms from GO_master_db 
go_chl <- go_master_db |>
  mutate(proteins = map(proteins, ~ intersect(.x, gene_ids_chl))) |>
  filter(lengths(proteins) > 0)

go_chl_list <- go_chl |>
  select(go_name, proteins) |>
  filter(!is.na(go_name), !startsWith(go_name, "obsolete")) |>
  tibble::deframe()

# Produce ranked list 
chl_lab_vs_wild_ranked <- lab_vs_wild_mp_da_chl |>
  select(prot_id, t) |>
  distinct() |>
  arrange(desc(t)) |>
  tibble::deframe()

# perform FGSEA
fgsea_GO_chl_lab_vs_wild <- fgsea(pathways = go_chl_list,
                                  stats = chl_lab_vs_wild_ranked,
                                  minSize = 10,
                                  eps = 0.0,
                                  maxSize = 300,
                                  nPermSimple = 10000
                                  
)

write_xlsx(fgsea_GO_chl_lab_vs_wild |>
             mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ",")),
           "output/06_functional_enrichment/GO_chl_gsea_res.xlsx")
saveRDS(fgsea_GO_chl_lab_vs_wild, "output/06_functional_enrichment/fgsea_GO_chl_lab_vs_wild.rds")

# How many singificant? 
nrow(fgsea_GO_chl_lab_vs_wild[get(sig_col) < sig_cut])

# Collapse significant pathways to reduce redundancy
collapsedPathways <- collapsePathways(fgsea_GO_chl_lab_vs_wild[order(pval)][get(sig_col) < sig_cut],
                                      go_chl_list, chl_lab_vs_wild_ranked)
# Extract collapsed pathways
mainPathwaysCHL <- fgsea_GO_chl_lab_vs_wild[pathway %in% collapsedPathways$parentPathways][
  order(-NES), pathway]

# Collapsed significant GO terms from either medium (BHI and CHL). 07 reads this
# file to build the Figure 3A heatmap. 
# NOTE (added in cleanup): the original file could not be located. This takes the
# union of the BHI and CHL collapsed terms above, which is my reading of the 
# Fig 3 caption ("significant terms ... in either BHI or CHL, after collapsing")
all_collapsed_sig_terms <- union(mainPathwaysBHI, mainPathwaysCHL)
saveRDS(all_collapsed_sig_terms, "proc/06_functional_enrichment/all_collapsed_sig_terms.rds")

##############################################################################
####### Prepare KEGG master database 
##############################################################################
set.seed(321)
# # Use KEGGREST to extract pathway names for KEGG gene identifiers 
# # ONLY RUN KEGG API STEPS ONCE AS WILL BLOCK YOUR IP ADDRESS
library(KEGGREST)

# Build a long format table of KEGG pathway to proteins mappings 
kegg_df_master <- annotations_master |>
  drop_na(kegg_pathways) |>
  filter(kegg_pathways != "") |>
  separate_longer_delim(kegg_pathways, ", ") |>
  select(kegg_pathways, brc_id) |>
  rename(kegg_id = kegg_pathways) |>
  distinct()

# Aggregate genes per KEGG gene id 
kegg_master_map <- kegg_df_master |>
  group_by(kegg_id) |>
  summarise(proteins = list(unique(brc_id)), .groups = "drop")

# Unique KEGG gene IDs 
unique_kegg_genes <- unique(kegg_master_map$kegg_id)

# Function to link one KEGG gene to its pathways 
get_kegg_links_one <- function(gene_id) {
  res <- tryCatch(KEGGREST::keggLink("pathway", gene_id), error = function(e) NULL)
  if (is.null(res) || length(res) == 0) return(tibble::tibble(kegg_id = gene_id, pathway_id = NA_character_))
  tibble::tibble(kegg_id = names(res), pathway_id = sub("^path:", "", unname(res)))
}


if (file.exists("proc/06_functional_enrichment/kegg_gene_to_pw_mapping.rds")) {
  gene_to_pathway <- readRDS("proc/06_functional_enrichment/kegg_gene_to_pw_mapping.rds")
} else{
  
  pb <- progress_bar$new(total = length(unique_kegg_genes),
                         format = "Querying KEGG [:bar] :current/:total (:percent) :eta")
  
  
  gene_to_pathway <- map_dfr(unique_kegg_genes, function(id) {
    pb$tick()
    get_kegg_links_one(id)
  })
  
  saveRDS(gene_to_pathway, "proc/06_functional_enrichment/kegg_gene_to_pw_mapping.rds")
  
}

# Clean up 
gene_to_pathway <- gene_to_pathway |>
  filter(!is.na(pathway_id))

# Function to map pathway names to IDs
get_pathway_name_one <- function(pathway_id) {
  res <- tryCatch(KEGGREST::keggGet(pathway_id), error = function(e) NULL)
  
  if (is.null(res) || length(res) == 0) {
    return(tibble::tibble(pathway_id = pathway_id, pathway_name = NA_character_))
  }
  
  rec <- res[[1]]
  pathway_name <- tryCatch({
    if (!is.null(rec$NAME)) {
      if (is.list(rec$NAME)) paste(unlist(rec$NAME), collapse = "; ")
      else as.character(rec$NAME)
    } else {
      NA_character_
    }
  }, error = function(e) NA_character_)
  
  tibble::tibble(pathway_id = pathway_id, pathway_name = pathway_name)
}

# Fetch pathway names 
unique_pathways <- unique(na.omit(gene_to_pathway$pathway_id))

if (file.exists("proc/06_functional_enrichment/kegg_pathway_names.rds")) {
  kegg_labels_master <- readRDS("proc/06_functional_enrichment/kegg_pathway_names.rds")
} else {
  
  # Initialize progress bar
  pb <- progress_bar$new(
    total = length(unique_pathways),
    format = "Fetching KEGG names [:bar] :current/:total (:percent) :eta"
  )
  
  # Safely map with controlled progress
  kegg_labels_master <- map_dfr(seq_along(unique_pathways), function(i) {
    pid <- unique_pathways[i]
    pb$tick()
    get_pathway_name_one(pid)
  })
  
  saveRDS(kegg_labels_master, "proc/06_functional_enrichment/kegg_pathway_names.rds")
  
}

# Clean pathway names - remove Yersinia pestis CO92 (biovar Orientalis)
kegg_labels_master <- kegg_labels_master |>
  mutate(pathway_name = stringr::str_remove(pathway_name, " - Yersinia pestis CO92 \\(biovar Orientalis\\)$"))


# Combine everything
kegg_master_db <- gene_to_pathway |>
  left_join(kegg_labels_master, by = "pathway_id") |>
  left_join(kegg_master_map, by = "kegg_id") |>
  select(pathway_id, pathway_name, proteins) |>
  distinct()

#-------
# Compare the number of proteins with pathway annotations in uniprot kegg and 
# bvbrc "pathways"

# make df containing all info to link back to main tab
final_pw_table <- kegg_df_master |>
  left_join(gene_to_pathway, by = "kegg_id") |>
  left_join(kegg_master_db, by = "pathway_id") |>
  select(-proteins) |>
  distinct() |>
  filter(!is.na(pathway_id)) |>
  select(-kegg_id)

# Combine bvbrc pathway and uniprot kegg into one named list for fgsea 

bvbrc_uniprot_pathways_proteins <- final_pw_table |>
  select(brc_id, pathway_name) |>
  bind_rows(annotations_master |> select(brc_id, pathway_name)) |>
  drop_na() |>
  group_by(pathway_name) |>
  summarise(proteins = list(unique(brc_id)), .groups = "drop") |>
  filter(lengths(proteins) > 0) |>
  tibble::deframe()

# fgsea - combined kegg pathways from bvbrc and uniprot database
# pull bhi only kegg pathways 
bvbrc_uniprot_pathways_bhi <- bvbrc_uniprot_pathways_proteins |>
  map(~ intersect(.x, gene_ids_bhi)) |>
  purrr::discard(~ length(.x) == 0)

# perform FGSEA
fgsea_kegg_bhi_lab_vs_wild <- fgsea(pathways = bvbrc_uniprot_pathways_bhi,
                                    stats = bhi_lab_vs_wild_ranked,
                                    minSize = 5,
                                    #eps = 0.0,
                                    maxSize = 100,
                                    nPermSimple = 10000
)


# Save full list 
saveRDS(fgsea_kegg_bhi_lab_vs_wild, "output/06_functional_enrichment/fgsea_kegg_bhi_lab_vs_wild.rds")

# Extract significant (padj < 0.1) pathways
sig_pathways <- fgsea_kegg_bhi_lab_vs_wild[get(sig_col) < sig_cut]

# how many?
nrow(sig_pathways) # 19

## Repeat for CHL
# pull CHL only kegg pathways 
bvbrc_uniprot_pathways_chl <- bvbrc_uniprot_pathways_proteins |>
  map(~ intersect(.x, gene_ids_chl)) |>
  purrr::discard(~ length(.x) == 0)

# perform FGSEA
fgsea_kegg_chl_lab_vs_wild <- fgsea(pathways = bvbrc_uniprot_pathways_chl,
                                    stats = chl_lab_vs_wild_ranked,
                                    minSize = 5,
                                    #eps = 0.0,
                                    maxSize = 100,
                                    nPermSimple = 10000
)


# Save full list 
saveRDS(fgsea_kegg_chl_lab_vs_wild, "output/06_functional_enrichment/fgsea_kegg_chl_lab_vs_wild.rds")

sig_pathways <- fgsea_kegg_chl_lab_vs_wild[get(sig_col) < sig_cut]

# how many?
nrow(sig_pathways) # 1


######## HEATMAP 

# ---- All KEGG pathways with padj < 0.1 in at least one of BHI or CHL ----
sig_bhi <- fgsea_kegg_bhi_lab_vs_wild |>
  filter(get(sig_col) < sig_cut) |>
  pull(pathway)

sig_chl <- fgsea_kegg_chl_lab_vs_wild |>
  filter(get(sig_col) < sig_cut) |>
  pull(pathway)

all_sig_pathways <- union(sig_bhi, sig_chl)
saveRDS(all_sig_pathways, "proc/06_functional_enrichment/all_sig_pathways_kegg.rds")
