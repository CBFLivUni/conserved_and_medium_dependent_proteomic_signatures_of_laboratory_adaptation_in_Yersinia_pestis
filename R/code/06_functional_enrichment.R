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
library(ComplexHeatmap)

# Resolve conflicts 
conflicts_prefer(tidytable::filter)
conflicts_prefer(tidytable::`%in%`)
conflicts_prefer(tidytable::select)
conflicts_prefer(tidytable::rename)
conflicts_prefer(tidytable::map)
conflicts_prefer(tidytable::desc)
conflicts_prefer(base::intersect)
conflicts_prefer(base::setdiff)
conflicts_prefer(base::union)

# Import useful functions and dataframes
source("code/00_functions.R")
load("output/04_differential_abundance/environment.RData")

###############################################################################
# Set significance filter for GSEA 
# Real data: padj < 0.1. Simulated data found nothing at that threshold, so it 
# uses the nominal p-value instead. Change this one line to switch

simulated_data <- TRUE
# Set lookup thresholds depending on dataset
sig_col <- if (simulated_data) "pval" else "padj"
sig_cut <- if(simulated_data) 0.05 else 0.1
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

if(!file.exists("proc/06_functional_enrichment")){
  dir.create("proc/06_functional_enrichment")
}

saveRDS(annotations_master, "proc/06_functional_enrichment/annotations_master.rds")

########
# Quick stats - how many proteins have go terms/pathways?
bvbrc_v_uniprot_summary_tab <- tibble::tibble(
  Source = c("BVBRC", "Uniprot"),
  Total = c(
    nrow(bvbrc_features),
    nrow(uniprot_features)
  ),
  With_GO = c(
    sum(bvbrc_features$go != ""),
    sum(uniprot_features$go_accessions != "" & !is.na(uniprot_features$go_accessions)) 
  ),
  With_Pathway = c(
    sum(!is.na(bvbrc_features$pathway_name)),
    sum(!is.na(uniprot_features$kegg_pathways))
  )
)

bvbrc_v_uniprot_summary_tab # Uniprot much higher - but may be very high level terms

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

# Pull all relevant proteins and GO terms from GO_master_db 
go_bhi <- go_master_db |>
  mutate(proteins = map(proteins, ~ intersect(.x, gene_ids_bhi))) |>
  filter(lengths(proteins) > 0)


# Check how many proteins present, is it similar to the number of proteins? 
# Pull all unique protein IDs from the GO sets
proteins_in_go <- go_bhi$proteins |> unlist() |> unique()

# Intersect with your original vector of all BHI gene IDs
overlap <- intersect(proteins_in_go, gene_ids_bhi)

# Quick summary
summary_tab <- tibble::tibble(
  category = c("Total in BHI", "In GO sets", "Overlap"),
  count = c(length(gene_ids_bhi),
            length(proteins_in_go),
            length(overlap))
)

summary_tab

## Summary ##
go_bhi_list <- go_bhi |>
  select(go_name, proteins) |>
  filter(!is.na(go_name), !startsWith(go_name, "obsolete")) |>
  tibble::deframe()

go_set_sizes <- tidytable::map_int(go_bhi_list, length)

go_set_sizes_bhi_df <- tibble::tibble(
  go_id = names(go_set_sizes),
  n_proteins = go_set_sizes
) |> 
  filter(!is.na(go_id)) |> 
  arrange(desc(n_proteins))

# Summary statistics of gene set sizes
go_set_sizes_bhi_df |> summarise(
  total_terms = n(),
  singleton_sets = sum(n_proteins == 1),
  small_1_5 = sum(n_proteins > 1 & n_proteins <= 5),
  medium_6_20 = sum(n_proteins >= 6 & n_proteins <= 20),
  large_21_250 = sum(n_proteins > 20 & n_proteins <= 250),
  very_large_251_plus = sum(n_proteins > 250)
)

# Save annotated set sizes table
if(!file.exists("output/06_functional_enrichment")){
  dir.create("output/06_functional_enrichment")
}

write.csv(go_set_sizes_bhi_df, "output/06_functional_enrichment/GO_bhi_gene_set_sizes.csv")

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
                             minSize = 2,
                             eps = 0.0,
                             maxSize = 250,
                             nPermSimple = 10000
                             )

# Quick check: are positive and negative FCs hugely unblanaced? 
nrow(lab_vs_wild_mp_da[logFC>0])
nrow(lab_vs_wild_mp_da[logFC<0])

# Save full list 
#write_xlsx(fgsea_GO_bhi_lab_vs_wild, "output/06_functional_enrichment/GO_bhi_gsea_res.xlsx")

# How many significant terms? 
#nrow(lab_vs_wild_mp_da[adj.P.Val<0.1])
nrow(fgsea_GO_bhi_lab_vs_wild[get(sig_col) < sig_cut]) # 0 

# Collapse significant pathways to reduce redundancy  
collapsedPathways <- collapsePathways(
  fgsea_GO_bhi_lab_vs_wild[order(pval)][get(sig_col) < sig_cut],
                                      go_bhi_list, bhi_lab_vs_wild_ranked)
# Extract collapsed pathways
mainPathways <- fgsea_GO_bhi_lab_vs_wild[pathway %in% collapsedPathways$mainPathways][
  order(-NES), pathway]

plotGseaTable(go_bhi_list[mainPathways], bhi_lab_vs_wild_ranked, fgsea_GO_bhi_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5.4, 1.8, 0.8, 1.0, 1.0),
               pathwayLabelStyle = list(size = 12)
)

if(!file.exists("output/06_functional_enrichment/plots")){
  dir.create("output/06_functional_enrichment/plots")
}

ggsave("output/06_functional_enrichment/plots/fgsea_GO_bhi_lab_v_wild_collapsed_pw.pdf", width = 14, height = 20)

###############################################################################
# 03b. FGSEA Dstl CHL
###############################################################################

# Pull all relevant proteins and GO terms from GO_master_db 
go_chl <- go_master_db |>
  mutate(proteins = map(proteins, ~ intersect(.x, gene_ids_chl))) |>
  filter(lengths(proteins) > 0)

# Check how many proteins present, is it similar to the total number of proteins? 
# Pull all unique protein IDs from the GO sets
proteins_in_go <- go_chl$proteins |> unlist() |> unique()

# Intersect with your original vector of all BHI gene IDs
overlap <- intersect(proteins_in_go, gene_ids_chl)

# Quick summary
summary_tab_chl <- tibble::tibble(
  category = c("Total in CHL", "In GO sets", "Overlap"),
  count = c(length(gene_ids_chl),
            length(proteins_in_go),
            length(overlap))
)

summary_tab_chl

go_chl_list <- go_chl |>
  select(go_name, proteins) |>
  filter(!is.na(go_name), !startsWith(go_name, "obsolete")) |>
  tibble::deframe()

## Summary ##
go_set_sizes <- tidytable::map_int(go_chl_list, length)

go_set_sizes_chl_df <- tibble::tibble(
  go_id = names(go_set_sizes),
  n_proteins = go_set_sizes
) |> 
  filter(!is.na(go_id)) |> 
  arrange(desc(n_proteins))

# Summary statistics of gene set sizes
go_set_sizes_chl_df |> summarise(
  total_terms = n(), #2947
  singleton_sets = sum(n_proteins == 1), #1280
  small_1_5 = sum(n_proteins > 1 & n_proteins <= 5), # 865
  medium_6_20 = sum(n_proteins >= 6 & n_proteins <= 20), #490
  large_21_250 = sum(n_proteins > 20 & n_proteins <= 250), #283
  very_large_251_plus = sum(n_proteins > 250), #29
  plus500 = sum(n_proteins > 500) #12
)


# Save annotated set sizes table
write.csv(go_set_sizes_chl_df, "output/06_functional_enrichment/GO_chl_gene_set_sizes.csv")


# Produce ranked list 
chl_lab_vs_wild_ranked <- lab_vs_wild_mp_da_chl |>
  select(prot_id, t) |>
  distinct() |>
  arrange(desc(t)) |>
  tibble::deframe()

# perform FGSEA
fgsea_GO_chl_lab_vs_wild <- fgsea(pathways = go_chl_list,
                                  stats = chl_lab_vs_wild_ranked,
                                  minSize = 2,
                                  eps = 0.0,
                                  maxSize = 250,
                                  nPermSimple = 10000
                                  
)

#write_xlsx(fgsea_GO_chl_lab_vs_wild, "output/06_functional_enrichment/GO_chl_gsea_res.xlsx")

# How many singificant? 
nrow(fgsea_GO_chl_lab_vs_wild[get(sig_col) < sig_cut])

# Plot significant pathways only
sig_pathways <- fgsea_GO_chl_lab_vs_wild[get(sig_col) < sig_cut, pathway]

plotGseaTable(go_chl_list[sig_pathways], chl_lab_vs_wild_ranked, fgsea_GO_chl_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5.4, 1.8, 0.8, 1.0, 1.0),
              pathwayLabelStyle = list(size = 12)
)

ggsave("output/06_functional_enrichment/plots/fgsea_GO_chl_lab_v_wild_sig_pw.pdf", width = 14, height = 20)


# Plot collapsed significant pathways
# Collapse significant pathways (use p <0.2) to reduce redundancy

collapsedPathways <- collapsePathways(fgsea_GO_chl_lab_vs_wild[order(pval)][get(sig_col) < sig_cut],
                                      go_chl_list, chl_lab_vs_wild_ranked)
# Extract collapsed pathways
mainPathways <- fgsea_GO_chl_lab_vs_wild[pathway %in% collapsedPathways$parentPathways][
  order(-NES), pathway]

plotGseaTable(go_chl_list[mainPathways], chl_lab_vs_wild_ranked, fgsea_GO_chl_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5.4, 1.8, 0.8, 1.0, 1.0),
              pathwayLabelStyle = list(size = 12)
)

ggsave("output/06_functional_enrichment/plots/fgsea_GO_chl_lab_v_wild_collapsed_pw.pdf", width = 14, height = 20)


# Plot pathways with 10 most positive and negative NES 
# Select top 10 pos and neg NES
top_pos <- fgsea_GO_chl_lab_vs_wild |>
  arrange(desc(NES)) |>
  slice_head(n = 10)

top_neg <- fgsea_GO_chl_lab_vs_wild |>
  arrange(NES) |>
  slice_head(n = 10) |>
  arrange(desc(NES))

top_n_pathways <- c(top_pos$pathway, top_neg$pathway)

plotGseaTable(go_chl_list[top_n_pathways], chl_lab_vs_wild_ranked, fgsea_GO_chl_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5.4, 1.8, 0.8, 1.0, 1.0),
              pathwayLabelStyle = list(size = 12)
)

ggsave("output/06_functional_enrichment/plots/fgsea_GO_chl_lab_v_wild_top10_updown.pdf", width = 14, height = 20)

########## HEATMAP
# Plot heatmap of BHI and CHL side by side 

### 1) Helper: significance stars
star_code <- function(p) {
  case_when(
    is.na(p)    ~ "",
    p < 0.01   ~ "***",
    p < 0.05    ~ "**",
    p < 0.1    ~ "*",
    TRUE        ~ ""
  )
}

### 2) Get top 20 pos & neg NES from each result (if sig)

get_top_terms <- function(fgsea_res, n = 20) {
  top_pos <- fgsea_res |> 
    filter(get(sig_col) < sig_cut) |>
    arrange(desc(NES)) |>
    slice_head(n = n)
  top_neg <- fgsea_res |> arrange(NES) |> 
    filter(get(sig_col) < sig_cut) |>
    slice_head(n = n)
  bind_rows(top_pos, top_neg)
}

bhi_top <- get_top_terms(fgsea_GO_bhi_lab_vs_wild, 20)
chl_top <- get_top_terms(fgsea_GO_chl_lab_vs_wild, 20)

### 3) Union of pathway names
all_top_terms <- union(bhi_top$pathway, chl_top$pathway)

### 4) Build combined table
heatmap_df <- data.frame(pathway = all_top_terms) |>
  # Add BHI NES + padj
  left_join(
    fgsea_GO_bhi_lab_vs_wild |> select(pathway, NES, padj) |>
      rename(NES_BHI = NES, padj_BHI = padj),
    by = "pathway"
  ) |>
  # Add CHL NES + padj
  left_join(
    fgsea_GO_chl_lab_vs_wild |> select(pathway, NES, padj) |>
      rename(NES_CHL = NES, padj_CHL = padj),
    by = "pathway"
  ) |>
  # Add stars
  mutate(
    star_BHI = star_code(padj_BHI),
    star_CHL = star_code(padj_CHL)
  )

### 5) Build matrices
nes_mat <- heatmap_df |>
  select(pathway, NES_BHI, NES_CHL) |>
  rename(BHI = NES_BHI, CHL = NES_CHL) |>
  tibble::column_to_rownames("pathway") |>
  as.matrix()

star_mat <- heatmap_df |>
  select(pathway, star_BHI, star_CHL) |>
  rename(BHI = star_BHI, CHL = star_CHL) |>
  tibble::column_to_rownames("pathway") |>
  as.matrix()

# 6) Define colour scheme for NES
heatmap_palette <- rev(colorRampPalette(c(
  "#B2182B",   # red
  "#F4A582",   # orange
  "white",
  "#92C5DE",   # light blue
  "#2166AC"    # dark blue
))(100))

col_fun <- circlize::colorRamp2(
  seq(min(nes_mat, na.rm=TRUE), max(nes_mat, na.rm=TRUE), length.out = 100),
  heatmap_palette
)

# Replace NAs with zeros for plotting sim data (shouldn't change real data)
nes_for_clust <- replace(nes_mat, is.na(nes_mat), 0)

# 7) Plot complex heatmap
ht <- Heatmap(
  nes_mat,
  name = "NES",
  col = col_fun,
  na_col = "grey90",
  cluster_rows = hclust(dist(nes_for_clust)),
  cluster_columns = FALSE,
  
  ## pheatmap-like cell borders
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5),
  
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 12),
  row_names_max_width = unit(17, "cm"),
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 14, fontface = "bold"),
  column_names_rot = 0,
  column_names_side = "top",
  column_names_centered = TRUE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    lab <- star_mat[i, j]
    if (!is.na(lab) && lab != "") {
      grid.text(lab, x, y, gp = gpar(fontsize = 10, fontface = "bold"))
    }
  },
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 14, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  ),
  row_dend_width = unit(2, "cm")
)

draw(ht, heatmap_legend_side = "bottom")
draw(ht, padding = unit(c(5,5,5,5), "mm"))

# this is saved manually with the viewer

##############################################################################
####### Prepare KEGG master database 
##############################################################################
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

# make gene:pathway list for comparison
kegg_pathways <- final_pw_table |>
  group_by(brc_id) |>
  summarise(
    kegg_pathways = paste(unique(pathway_name), collapse = ", "),
    .groups = "drop"
  )

# combine with pathways from bvbrc 
bvbrc_uniprot_pathways <- annotations_master |>
  select(brc_id, pathway_name) |>
  rename(bvbrc_pathways = pathway_name) |>
  left_join(kegg_pathways, by = "brc_id")

# from inspection, worthwhile combining the two sets of pathway annotations 


# 1. Pull all unique proteins from the KEGG mapping
proteins_in_kegg <- kegg_master_db$proteins |> unlist() |> unique()

# 2. Pull all proteins that have a known pathway_name in the annotations table
proteins_in_annotations <- annotations_master |>
  filter(!is.na(pathway_name) & pathway_name != "") |>
  pull(brc_id) |>
  unique()

# 3. Compute overlap
overlap <- intersect(proteins_in_kegg, proteins_in_annotations)

# 4. Summarize counts
summary_tab <- tibble::tibble(
  category = c("Total in annotations", "In KEGG master db", "Overlap"),
  count = c(length(proteins_in_annotations),
            length(proteins_in_kegg),
            length(overlap))
)

summary_tab

# ---------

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
                                  minSize = 2,
                                  #eps = 0.0,
                                  maxSize = 100,
                                  nPermSimple = 10000
)


# Save full list 
#write_xlsx(fgsea_kegg_bhi_lab_vs_wild, "output/06_functional_enrichment/KEGG_bhi_gsea_res.xlsx")

# Extract significant (padj < 0.1) pathways
sig_pathways <- fgsea_kegg_bhi_lab_vs_wild[get(sig_col) < sig_cut]

# Order by descending NES 
sig_pathways <- sig_pathways[order(-NES)]

# Extract pathway names 
sig_pathway_names <- sig_pathways$pathway

# Plot GSEA for all significant pathways
plotGseaTable(
  bvbrc_uniprot_pathways_bhi[sig_pathway_names], bhi_lab_vs_wild_ranked, fgsea_kegg_bhi_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5, 2.2, 0.8, 1.0, 1.0),
              pathwayLabelStyle = list(size = 12)
)

ggsave("output/06_functional_enrichment/plots/fgsea_KEGG_bhi_lab_v_wild_signif.pdf", width = 8, height = 6)

## Repeat for CHL
# pull CHL only kegg pathways 
bvbrc_uniprot_pathways_chl <- bvbrc_uniprot_pathways_proteins |>
  map(~ intersect(.x, gene_ids_chl)) |>
  purrr::discard(~ length(.x) == 0)

# perform FGSEA
fgsea_kegg_chl_lab_vs_wild <- fgsea(pathways = bvbrc_uniprot_pathways_chl,
                                    stats = chl_lab_vs_wild_ranked,
                                    minSize = 2,
                                    #eps = 0.0,
                                    maxSize = 100,
                                    nPermSimple = 10000
)


# Save full list 
#write_xlsx(fgsea_kegg_chl_lab_vs_wild, "output/06_functional_enrichment/KEGG_chl_gsea_res.xlsx")

# Collapse significant pathways to reduce redundancy   
collapsedPathways <- collapsePathways(fgsea_kegg_chl_lab_vs_wild[order(pval)], 
                                      bvbrc_uniprot_pathways_chl, chl_lab_vs_wild_ranked)
# Extract collapsed pathways
mainPathways <- fgsea_kegg_chl_lab_vs_wild[pathway %in% collapsedPathways$mainPathways][
  order(-NES), pathway]

plotGseaTable(bvbrc_uniprot_pathways_chl[mainPathways], chl_lab_vs_wild_ranked, fgsea_kegg_chl_lab_vs_wild, 
              gseaParam = 0.1,
              colwidths = c(5.4, 1.8, 0.8, 1.0, 1.0),
              pathwayLabelStyle = list(size = 12)
)


######## HEATMAP 

# ---- All KEGG pathways with padj < 0.1 in at least one of BHI or CHL ----
sig_bhi <- fgsea_kegg_bhi_lab_vs_wild |>
filter(get(sig_col) < sig_cut) |>
  pull(pathway)

sig_chl <- fgsea_kegg_chl_lab_vs_wild |>
  filter(get(sig_col) < sig_cut) |>
  pull(pathway)

all_sig_pathways <- union(sig_bhi, sig_chl)

# ---- Combine NES and padj for both datasets ----
kegg_heatmap_df <- data.frame(pathway = all_sig_pathways) |>
  left_join(fgsea_kegg_bhi_lab_vs_wild |> select(pathway, NES, padj) |>
              rename(NES_BHI = NES, padj_BHI = padj),
            by = "pathway") |>
  left_join(fgsea_kegg_chl_lab_vs_wild |> select(pathway, NES, padj) |>
              rename(NES_CHL = NES, padj_CHL = padj),
            by = "pathway") |>
  mutate(
    star_BHI = star_code(padj_BHI),
    star_CHL = star_code(padj_CHL)
  )

### 5) Build matrices
kegg_nes_mat <- kegg_heatmap_df |>
  select(pathway, NES_BHI, NES_CHL) |>
  rename(BHI = NES_BHI, CHL = NES_CHL) |>
  tibble::column_to_rownames("pathway") |>
  as.matrix()

kegg_star_mat <- kegg_heatmap_df |>
  select(pathway, star_BHI, star_CHL) |>
  rename(BHI = star_BHI, CHL = star_CHL) |>
  tibble::column_to_rownames("pathway") |>
  as.matrix()

# 6) Define colour scheme for NES

# center symmetrically around zero:
max(abs(kegg_nes_mat), na.rm = TRUE)
# max absolute value is 2.65591 - center heatmap from 3 to -3

col_fun <- circlize::colorRamp2(
  c(-3, -3/2, 0, 3/2, 3),
  rev(c(
    "#B2182B",   # red
    "#F4A582",   # orange
    "white",
    "#92C5DE",   # light blue
    "#2166AC"    # dark blue
  ))
)


# 7) Plot complex heatmap
ht <- Heatmap(
  kegg_nes_mat,
  name = "NES",
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  ## pheatmap-like cell borders
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5),
  
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 12),
  row_names_max_width = unit(15, "cm"),
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 14, fontface = "bold"),
  column_names_rot = 0,
  column_names_side = "top",
  column_names_centered = TRUE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    lab <- kegg_star_mat[i, j]
    if (!is.na(lab) && lab != "") {
      grid.text(lab, x, y, gp = gpar(fontsize = 10, fontface = "bold"))
    }
  },
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 14, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  ),
  row_dend_width = unit(2, "cm")
)

draw(ht, heatmap_legend_side = "bottom")

save.image("output/06_functional_enrichment/environment.RData")
