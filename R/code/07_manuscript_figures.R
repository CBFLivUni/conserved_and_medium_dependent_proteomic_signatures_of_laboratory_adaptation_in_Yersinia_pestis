## Figures for pestis manuscript
# load libraries 
library(tidytable)
library(ggplot2)
library(ggrepel)
library(ggdist)
library(ggbeeswarm)
library(patchwork)
library(ComplexHeatmap)
library(tibble)
library(VennDiagram)
library(stringr)
library(ggpubr)

# Load functiond
source("code/00_functions.R")
source("code/00_settings.R") # simulated_data flag

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/07_MS_figures/supplementary_tables")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}


#---- Read in necessary data objects ####

# Metadata and imputed matrices
meta <- readRDS("proc/02_exploratory_data_analysis/meta_bhi.rds")
meta_dstl_chl <- readRDS("proc/02_exploratory_data_analysis/meta_dstl_chl.rds")

dstl_bhi_log2_minprob_mat <- readRDS(
  "proc/04_differential_abundance/dstl_bhi_log2_minprob_mat.rds")

dstl_chl_log2_minprob_mat <- readRDS(
  "proc/04_differential_abundance/dstl_chl_log2_minprob_mat.rds")

# Limma output 
lab_vs_wild_mp_da <- readRDS("proc/04_differential_abundance/lab_vs_wild_mp_da.rds")
lab_vs_wild_mp_da_chl <- readRDS("proc/04_differential_abundance/lab_vs_wild_mp_da_chl.rds")

# Long format minprob-impute data
dstl_bhi_log2_minprob_long <- readRDS("proc/05_AUROC_biomarker_ID/dstl_bhi_log2_minprob_long.rds")
dstl_chl_log2_minprob_long <- readRDS("proc/05_AUROC_biomarker_ID/dstl_chl_log2_minprob_long.rds")

# Perfect biomarker protein lists
perfect_roc_mp_prots <- readRDS("proc/05_AUROC_biomarker_ID/perfect_roc_mp_bhi_prots.rds")
perfect_roc_chl_mp_prots <- readRDS("proc/05_AUROC_biomarker_ID/perfect_roc_chl_mp_prots.rds")
dstl_perfect_biomarkers <- readRDS("output/05_auroc_biomarker_ID/perfect_biomarkers_shared.rds")

# roc stats 
bhi_roc_stats <- read.csv("output/05_auroc_biomarker_ID/bhi_da_mp_roc_stats.csv")[,-1]
chl_roc_stats <- read.csv("output/05_auroc_biomarker_ID/chl_da_mp_roc_stats.csv")[,-1]

# fgsea results
#GO
fgsea_GO_bhi_lab_vs_wild <- readRDS("output/06_functional_enrichment/fgsea_GO_bhi_lab_vs_wild.rds")
fgsea_GO_chl_lab_vs_wild <- readRDS("output/06_functional_enrichment/fgsea_GO_chl_lab_vs_wild.rds")
all_collapsed_sig_terms <- readRDS("proc/06_functional_enrichment/all_collapsed_sig_terms.rds")

# KEGG
fgsea_kegg_bhi_lab_vs_wild <- readRDS("output/06_functional_enrichment/fgsea_kegg_bhi_lab_vs_wild.rds")
fgsea_kegg_chl_lab_vs_wild <- readRDS("output/06_functional_enrichment/fgsea_kegg_chl_lab_vs_wild.rds")
all_sig_pathways <- readRDS("proc/06_functional_enrichment/all_sig_pathways_kegg.rds")

#---- Manuscript stats
# how many unique proteins in BHI
length(unique(dstl_bhi_log2_minprob_long$prot_id))
# how many uniqie in CHL
length(unique(dstl_chl_log2_minprob_long$prot_id))

combined_nprots <- bind_rows(
  dstl_bhi_log2_minprob_long |> mutate(media = "BHI"),
  dstl_chl_log2_minprob_long |> mutate(media = "CHL")
) |>
  filter(imputed == FALSE) |>
  summarise(n_prots = mean(n_distinct(prot_id)), 
            .by = c(sample_id, group, media))

# range of vals in BHI Lab
combined_nprots |>
  filter(media == "BHI", group == "Lab") |>
  pull(n_prots) |>
  min()
combined_nprots |>
  filter(media == "BHI", group == "Lab") |>
  pull(n_prots) |>
  max()
combined_nprots |>
  filter(media == "BHI", group == "Wildtype") |>
  pull(n_prots) |>
  min()
combined_nprots |>
  filter(media == "BHI", group == "Wildtype") |>
  pull(n_prots) |>
  max()

# range of vals in CHL 
combined_nprots |>
  filter(media == "CHL", group == "Lab") |>
  pull(n_prots) |>
  min()
combined_nprots |>
  filter(media == "CHL", group == "Lab") |>
  pull(n_prots) |>
  max()
combined_nprots |>
  filter(media == "CHL", group == "Wildtype") |>
  pull(n_prots) |>
  min()
combined_nprots |>
  filter(media == "CHL", group == "Wildtype") |>
  pull(n_prots) |>
  max()


# ---- Figure 1 ####
# 1A: Biorender experimental design figure
# 1B: PCAs

# Create a combined factor for legend
meta <- meta |> 
  mutate(legend_group = case_when(
    group == "Wildtype" ~ "BHI:MP",
    group == "Lab" ~ "BHI:LP"
  ))

meta_dstl_chl <- meta_dstl_chl |>
  mutate(legend_group = case_when(
    group == "Wildtype" ~ "CHL:MP",
    group == "Lab" ~ "CHL:LP"
  ))

# define colour palettes
bhi_pal_legend <- c(
  "BHI:LP" = "#0F425C",
  "BHI:MP" = "#7FB3C8"
)

chl_pal_legend <- c(
  "CHL:LP" = "#7F3B08",
  "CHL:MP" = "#D9A774"
)

combined_pal <- c(bhi_pal_legend, chl_pal_legend)

# Create PCA objects
pca_dstl_bhi_log2_minprob <- prcomp(
  t(dstl_bhi_log2_minprob_mat),
  scale = FALSE
)

pca_dstl_chl_log2_minprob <- prcomp(
  t(dstl_chl_log2_minprob_mat),
  scale = FALSE
)

# Plot PCs 1 and 2
pca_dstl_bhi_log2_minprob_pc1_pc2 <- pca_scatter(
  pca_dstl_bhi_log2_minprob, meta,
  group = "legend_group", pc = c(1, 2)) +
  scale_fill_manual(values = combined_pal) +
  scale_colour_manual(values = combined_pal) +
  labs(fill = NULL) +
  theme_bw_black(base_size = 14)


pca_dstl_chl_log2_minprob_pc1_pc2 <- pca_scatter(
  pca_dstl_chl_log2_minprob, meta_dstl_chl,
  group = "legend_group", pc = c(1, 2)) +
  scale_fill_manual(values = combined_pal) +
  scale_colour_manual(values = combined_pal) +
  labs(fill = NULL) +
  theme_bw_black(base_size = 14)

# Combine plots side by side 
(pca_dstl_bhi_log2_minprob_pc1_pc2 + pca_dstl_chl_log2_minprob_pc1_pc2) +
  plot_layout(guides = "collect") &
  #theme_bw_black(base_size = 12) &
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    aspect.ratio = 1
  ) 

ggsave("output/07_MS_figures/Fig1b_pca.png",
       width = 7, height = 4,
       dpi = 600)


# ---- Figure 2
# Figure 2A: volcano plots 

## Volcanoes 
# BHI
lab_vs_wild_mp_da <- lab_vs_wild_mp_da |>
  mutate(
    sig_direction = case_when(
      adj.P.Val < 0.05 & logFC > 0 ~ "Up",
      adj.P.Val < 0.05 & logFC < 0 ~ "Down",
      TRUE ~ "ns"
    ),
    sig_direction = factor(sig_direction, levels = c("Up", "Down", "ns"))
  )

# lab_vs_wild_mp_da <- results_mp |>
#   tibble::as_tibble(rownames = "prot_id") |>
#   mutate(point_colour = case_when(
#     prot_id %in% dstl_perfect_biomarkers ~ "Biomarker",
#     adj.P.Val < 0.05 ~ "Significant",
#     TRUE ~ "n.s."
#   ))

lab_vs_wild_mp_da_chl <- lab_vs_wild_mp_da_chl |>
  mutate(
    sig_direction = case_when(
      adj.P.Val < 0.05 & logFC > 0 ~ "Up",
      adj.P.Val < 0.05 & logFC < 0 ~ "Down",
      TRUE ~ "ns"
    ),
    sig_direction = factor(sig_direction, levels = c("Up", "Down", "ns"))
  )

# lab_vs_wild_mp_da_chl <- lab_vs_wild_mp_da_chl |>
#   mutate(point_colour = case_when(
#     prot_id %in% dstl_perfect_biomarkers ~ "Biomarker",
#     adj.P.Val < 0.05 ~ "Significant",
#     TRUE ~ "n.s."
#   ))

sig_colours <- c("Up" = "firebrick", "Down" = "dodgerblue4", "ns" = "black")
#sig_colours <- c("Biomarker" = "dodgerblue4", "Significant" = "firebrick", "n.s." = "black")

lab_vs_wild_mp_da_volcano <- ggplot(lab_vs_wild_mp_da,
                                    aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(fill = sig_direction),
             alpha = 0.6,
             shape = 21,
             colour = "white",
             stroke = 0.01,
             size = 2.5) +
  scale_fill_manual(values = sig_colours, name = NULL, drop = FALSE) +
  theme_bw_black(base_size = 16) +
  # theme(legend.position = "none") +
  labs(x = expression(Log[2]~fold~change),
       y = expression("−"*Log[10]*"(p-value)")
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  # geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("BHI")


lab_vs_wild_mp_da_chl_volcano <- ggplot(lab_vs_wild_mp_da_chl,
                                        aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(fill = sig_direction),
             alpha = 0.6,
             shape = 21,
             colour = "white",
             stroke = 0.01,
             size = 2.5) +
  scale_fill_manual(values = sig_colours, name = NULL, drop = FALSE) +
  theme_bw_black(base_size = 16) +
  #  theme(legend.position = "none") +
  labs(x = expression(Log[2]~fold~change),
       y = expression("−"*Log[10]*"(p-value)")
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  # geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("CHL")

lab_vs_wild_mp_da_volcano + lab_vs_wild_mp_da_chl_volcano +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave("output/07_MS_figures/Fig2ab_volcanoes_biomarkers_annot.svg",
       width = 8.5, height = 4,
       dpi = 300)

# Fig 2C 
# Venn plot of DA proteins in BHI and CHL
venn_list <- list(
  BHI = lab_vs_wild_mp_da |> filter(adj.P.Val < 0.05) |>
    pull(prot_id),
  CHL = lab_vs_wild_mp_da_chl |> filter(adj.P.Val < 0.05) |>
    pull(prot_id)
)

venn.plot <- venn.diagram(
  x = venn_list,
  filename = NULL,
  scaled = TRUE,
  
  # Colour match to prev plots
  fill = c("#4C72B0", "#DD8452"),
  alpha = 0.65,
  
  #Circle borders
  col = c("#2C3E50", "#7E5109"),
  lwd = 2,
  
  # Category names 
  category.names = c("BHI", "CHL"),
  cat.cex = 3,
  #cat.fontface = "bold",
  cat.fontfamily = "Helvetica",
  
  # Cat name positions
  #cat.pos = c(-20, 20),  # left/right category text angles
  cat.dist = c(0.1, 0.1),  # distance *away* from circles (increase if still too close)
  
  # Numbers inside diagram
  # Numbers inside the diagram
  cex = 2.5,
  fontfamily = "Helvetica",
  fontface = "bold",
  
  # General appearance
  margin = 0.1
  
)

# View it
grid.newpage()
grid.draw(venn.plot)

# Save it
png("output/07_MS_figures/Fig2C_venn_bhi_chl_DA.png", width = 2000, height = 2000, res = 300)
grid.newpage()
grid.draw(venn.plot)
dev.off()

svg("output/07_MS_figures/Fig2C_venn_bhi_chl_DA.svg")
grid.newpage()
grid.draw(venn.plot)
dev.off()

# Fig 2D
# Scatter plot of 377 shared DA proteins showing correlation of logFC direction

all_stats_bhi <- lab_vs_wild_mp_da |>
  select(prot_id, logFC, adj.P.Val) |>
  left_join(bhi_roc_stats |> select(predictor, auc), by = c("prot_id" = "predictor") )

all_stats_chl <- lab_vs_wild_mp_da_chl |>
  select(prot_id, logFC, adj.P.Val) |>
  left_join(chl_roc_stats |> select(predictor, auc), by = c("prot_id" = "predictor")
  )

merge <- all_stats_bhi |>
  rename(logFC_bhi = logFC,
         adjP_bhi = adj.P.Val,
         auc_bhi = auc) |>
  full_join(all_stats_chl |>
              rename(
                logFC_chl = logFC,
                adjP_chl = adj.P.Val,
                auc_chl = auc
              ))

merge <- merge |>
  mutate(
    sig_bhi = adjP_bhi < 0.05,
    sig_chl = adjP_chl < 0.05,
    up_bhi = sig_bhi & logFC_bhi > 0,
    down_bhi = sig_bhi & logFC_bhi < 0,
    up_chl   = sig_chl & logFC_chl > 0,
    down_chl = sig_chl & logFC_chl < 0
  )

# calculate stats for main text
# per dataset counts 
merge |>
  summarise(
    n_sig_bhi  = sum(sig_bhi, na.rm = TRUE),
    n_up_bhi   = sum(up_bhi, na.rm = TRUE),
    n_down_bhi = sum(down_bhi, na.rm = TRUE),
    n_sig_chl  = sum(sig_chl, na.rm = TRUE),
    n_up_chl   = sum(up_chl, na.rm = TRUE),
    n_down_chl = sum(down_chl, na.rm = TRUE)
  )

# overlap between the two
merge |>
  summarise(
    n_sig_both       = sum(sig_bhi & sig_chl, na.rm = TRUE),
    n_up_both        = sum(up_bhi & up_chl, na.rm = TRUE),
    n_down_both      = sum(down_bhi & down_chl, na.rm = TRUE),
    n_opposite_dir    = sum(sig_bhi & sig_chl & sign(logFC_bhi) != sign(logFC_chl), na.rm = TRUE),
    n_up_bhi_only = sum(sig_bhi & sig_chl & logFC_bhi > 0 & logFC_chl < 0, na.rm = T),
    n_up_chl_only = sum(sig_bhi & sig_chl & logFC_chl > 0 & logFC_bhi < 0, na.rm = T)
  )

# pull the 377 shared DA proteins for plotting
shared <- merge |>
  filter(!is.na(logFC_bhi), !is.na(logFC_chl)) |>   # the 377 proteins present in both
  filter(sig_bhi & sig_chl) |>
  mutate(direction = case_when(
    logFC_bhi > 0 & logFC_chl > 0 ~ "Up in both",
    logFC_bhi < 0 & logFC_chl < 0 ~ "Down in both",
    logFC_bhi > 0 & logFC_chl < 0 ~ "Up BHI / Down CHL",
    logFC_bhi < 0 & logFC_chl > 0 ~ "Down BHI / Up CHL"
  ))

# pull some of the top logfc proteins, for annotation
shared <- shared |>
  mutate(abs_bhi = abs(logFC_bhi),
         abs_chl = abs(logFC_chl))

top_bhi <- shared |> slice_max(abs_bhi, n=5)
top_chl <- shared |> slice_max(abs_chl, n=5)

top_both <- shared |> 
  mutate(magnitude = sqrt(logFC_bhi^2 + logFC_chl^2)) |>
  slice_max(magnitude, n = 10)

top_hits <- bind_rows(top_bhi, top_chl, top_both) |>
  distinct(prot_id, .keep_all = TRUE)

#  Prepare annotation labels
prot_annots <- dstl_bhi_log2_minprob_long |>
  select(prot_id, product) |>
  distinct() |>
  mutate(
    short_id = str_remove(prot_id, "^fig\\|214092\\.21\\."),
    product_clean = str_remove(product, " \\(.*"),
    product_clean = case_when(
      prot_id == "fig|214092.21.peg.2327" ~ "PgaA",
      prot_id == "fig|214092.21.peg.2328" ~ "PgaB",
      prot_id == "fig|214092.21.peg.2330" ~ "PgaD",
      prot_id == "fig|214092.21.peg.3046" ~ "GltI",
      prot_id == "fig|214092.21.peg.3220" ~ "HisJ",
      prot_id == "fig|214092.21.peg.3355" ~ "Ail precursor",
      prot_id == "fig|214092.21.peg.2707" ~ "YdgH",
      TRUE ~ product_clean
    ),
    label_wrapped = str_wrap(product_clean, width = 30)
  ) |>
  select(prot_id, label_wrapped)

top_hits <- top_hits |>
  left_join(prot_annots)

ggplot(shared, aes(x = logFC_bhi, y = logFC_chl, colour = direction)) +
  geom_point(alpha = 0.7, size = 2.75) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_text_repel(data = top_hits, aes(label = label_wrapped),
                  size = 5, colour = "black", show.legend = FALSE,
                  lineheight = 0.9, segment.colour = "grey40",
                  segment.size = 0.4, 
                  min.segment.length = 0,
                  box.padding = 0.3,
                  point.padding = 0.1,
                  force = 2,
                  max.overlaps = 20) +
  geom_point(data = top_hits, aes(x = logFC_bhi, y = logFC_chl),
             shape = 21, size = 3.5, stroke = 0.4, colour = "black", fill = NA) +
  scale_colour_manual(values = c("Up in both" = "firebrick3",
                                 "Down in both" = "dodgerblue4",
                                 "Up BHI / Down CHL" = "#F6C65B",
                                 "Down BHI / Up CHL" = "#CDB7E9")) +
  labs(x = "logFC (BHI)", y = "logFC (CHL)", colour = NULL) +
  theme_bw_black(base_size = 18) +
  theme(legend.position = "bottom")

ggsave("output/07_MS_figures/Fig2D_377_shared_DA_annot.svg", 
       width = 9, height = 6.5, dpi = 300)

# ----- Figure 3 
# FGSEA

# A: GO heatmap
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

### 2) Build combined table
heatmap_df <- data.frame(pathway = all_collapsed_sig_terms) |>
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

### 3) Build matrices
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

col_fun_bhi <- circlize::colorRamp2(
  seq(min(nes_mat, na.rm=TRUE), max(nes_mat, na.rm=TRUE), length.out = 100),
  heatmap_palette
)

# 7) Plot complex heatmap
ht <- Heatmap(
  nes_mat,
  name = "NES",
  col = col_fun_bhi,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  ## pheatmap-like cell borders
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5),
  
  show_row_names = TRUE,
  show_row_dend = FALSE,
  row_names_gp = gpar(fontsize = 16),
  row_names_max_width = unit(17, "cm"),
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 22, fontface = "bold"),
  column_names_rot = 0,
  column_names_side = "top",
  column_names_centered = TRUE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    lab <- star_mat[i, j]
    if (!is.na(lab) && lab != "") {
      grid.text(lab, x, y, gp = gpar(fontsize = 14, fontface = "bold"))
    }
  },
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 14, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  )
)

# draw(ht, heatmap_legend_side = "bottom")
draw(ht, padding = unit(c(5,5,5,5), "mm"))

# save
pdf("output/07_MS_figures/fgsea_go_heatmap_final.pdf", width = 8.5, height = 8)
draw(ht, padding = unit(c(5,5,5,5), "mm"))
dev.off()

# B: KEGG heatmap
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

### Build matrices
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

# Define colour scheme for NES

# center symmetrically around zero:
nes_max <- max(abs(kegg_nes_mat), na.rm = TRUE)

col_fun_kegg <- circlize::colorRamp2(
  c(-3, -1.5, 0, 1.5, 3),
  rev(c(
    "#B2182B",   # red
    "#F4A582",   # orange
    "white",
    "#92C5DE",   # light blue
    "#2166AC"    # dark blue
  ))
)

# 7) Plot complex heatmap
ht_kegg <- Heatmap(
  kegg_nes_mat,
  name = "NES",
  col = col_fun_kegg,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  ## pheatmap-like cell borders
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5),
  
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 16),
  row_names_max_width = unit(15, "cm"),
  show_column_names = TRUE,
  show_row_dend = FALSE,
  column_names_gp = gpar(fontsize = 20, fontface = "bold"),
  column_names_rot = 0,
  column_names_side = "top",
  column_names_centered = TRUE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    lab <- kegg_star_mat[i, j]
    if (!is.na(lab) && lab != "") {
      grid.text(lab, x, y, gp = gpar(fontsize = 14, fontface = "bold"))
    }
  },
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 14, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  )
)

draw(ht_kegg, padding = unit(c(5,5,5,5), "mm"))

pdf("output/07_MS_figures/fgsea_kegg_heatmap_final.pdf", width = 7.5, height = 6)
draw(ht_kegg, padding = unit(c(5,5,5,5), "mm"))
dev.off()

# ------ Figure 4 
# A: Venn 
# Venn of perfect biomarkers
venn_list <- list(
  BHI = perfect_roc_mp_prots,
  CHL = perfect_roc_chl_mp_prots
)

venn.plot <- venn.diagram(
  x = venn_list,
  filename = NULL,
  scaled = TRUE,
  
  # Colour match to prev plots
  fill = c("#4C72B0", "#DD8452"),
  alpha = 0.65,
  
  #Circle borders
  col = c("#2C3E50", "#7E5109"),
  lwd = 2,
  
  # Category names 
  category.names = c("BHI", "CHL"),
  cat.cex = 3,
  #cat.fontface = "bold",
  cat.fontfamily = "Helvetica",
  
  # Cat name positions
  #cat.pos = c(-20, 20),  # left/right category text angles
  cat.dist = c(0.1, 0.1),  # distance *away* from circles (increase if still too close)
  
  # Numbers inside diagram
  # Numbers inside the diagram
  cex = 2.5,
  fontfamily = "Helvetica",
  fontface = "bold",
  
  # General appearance
  margin = 0.1
  
)

# View it
grid.newpage()
grid.draw(venn.plot)

# Save it
png("output/07_MS_figures/Fig4A_venn_bhi_chl_perf.png", width = 2000, height = 2000, res = 300)
grid.newpage()
grid.draw(venn.plot)
dev.off()

svg("output/07_MS_figures/Fig4A_venn_bhi_chl_perf.svg")
grid.newpage()
grid.draw(venn.plot)
dev.off()



# Fig 4B
# Heatmaps of perfect biomarkers
#  Prepare annotation labels
perfect_long_name <- dstl_bhi_log2_minprob_long |>
  select(prot_id, product) |>
  distinct() |>
  mutate(
    short_id = str_remove(prot_id, "^fig\\|214092\\.21\\."),
    product_clean = str_remove(product, " \\(.*"),
    label_wrapped = paste0(short_id, ": ", product_clean)
  ) |>
  select(prot_id, product_clean)

# shorten really long names 
perfect_long_name <- perfect_long_name |>
  mutate(product_clean = case_when(
    prot_id == "fig|214092.21.peg.3996" ~ "Cell division-associated zinc metalloprotease FtsH",
    TRUE ~ product_clean
    
  ))

# Extract and annotate both matrices
prep_mat <- function(mat, annot_tbl) {
  mat |>
    as.data.frame() |>
    rownames_to_column("prot_id") |>
    left_join(annot_tbl, by = "prot_id") |>
    # row names must be unique; only changes anything if two proteins share a name
    mutate(product_clean = if (anyDuplicated(product_clean) > 0) make.unique(product_clean) else product_clean) |>
    select(-prot_id) |>
    column_to_rownames("product_clean") |>
    as.matrix()
  
}

bhi_mat <- prep_mat(dstl_bhi_log2_minprob_mat[dstl_perfect_biomarkers, ], perfect_long_name)
chl_mat <- prep_mat(dstl_chl_log2_minprob_mat[dstl_perfect_biomarkers, ], perfect_long_name)

# Scale rows
bhi_mat_scaled <- t(scale(t(bhi_mat)))
chl_mat_scaled <- t(scale(t(chl_mat)))

# Perform clustering (on BHI, then order CHL same)
dist_rows <- as.dist(1 - cor(t(bhi_mat_scaled), method = "pearson"))
clust_rows <- hclust(dist_rows, method = "ward.D2")
fixed_row_order <- clust_rows$labels[clust_rows$order]

# Reorder matrices
bhi_mat_scaled <- bhi_mat_scaled[fixed_row_order, ]
chl_mat_scaled <- chl_mat_scaled[fixed_row_order, ]

# Shared colour scale across both media
# Get min and max of the scaled matrix
global_min <- min(c(bhi_mat_scaled, chl_mat_scaled), na.rm = TRUE)
global_max <- max(c(bhi_mat_scaled, chl_mat_scaled), na.rm = TRUE)
abs_max <- max(abs(global_min), abs(global_max))
my_breaks <- seq(-abs_max, abs_max, length.out = 101)
# Define a diverging palette from blue to white to red, centered at 0
heatmap_palette <- rev(colorRampPalette(RColorBrewer::brewer.pal(11, "RdBu"))(100))

ha_bhi <- HeatmapAnnotation(
  Group = meta$legend_group,
  col = list(Group = bhi_pal_legend),
  border = TRUE,
  annotation_legend_param = list(
    Group = list(
      title_gp = gpar(fontsize = 13, fontface = "bold"),
      labels_gp = gpar(fontsize = 12)
    )
  )
)

ha_chl <- HeatmapAnnotation(
  Group = meta_dstl_chl$legend_group,
  col = list(Group = chl_pal_legend),
  border = TRUE,annotation_legend_param = list(
    Group = list(
      title_gp = gpar(fontsize = 13, fontface = "bold"),
      labels_gp = gpar(fontsize = 12)
    )
  )
)

# Construct heatmaps
heatmap_bhi <- Heatmap(
  bhi_mat_scaled,
  col = heatmap_palette,
  name = "Z-score",
  top_annotation = ha_bhi,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  clustering_distance_columns = "pearson",
  clustering_method_columns = "ward.D2",
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 13),
  show_column_names = FALSE,
  show_row_dend = FALSE,
  row_names_max_width = unit(17, "cm"),
  column_title = NULL,
  row_title = NULL,
  heatmap_legend_param = list(
    title = "Scaled abundance",
    at = c(-abs_max, 0, abs_max),
    labels = c(paste0("≤", round(-abs_max, 1)), "0", paste0("≥", round(abs_max, 1))),
    title_gp = gpar(fontsize = 13, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  )
  
)


heatmap_chl <- Heatmap(
  chl_mat_scaled,
  col = heatmap_palette,
  name = "Z-score",
  top_annotation = ha_chl,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  clustering_distance_columns = "pearson",
  clustering_method_columns = "ward.D2",
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 13),
  show_column_names = FALSE,
  show_row_dend = FALSE,
  row_names_max_width = unit(17, "cm"),
  column_title = NULL,
  row_title = NULL,
  heatmap_legend_param = list(
    title = "Scaled abundance",
    at = c(-abs_max, 0, abs_max),
    labels = c(paste0("≤", round(-abs_max, 1)), "0", paste0("≥", round(abs_max, 1))),
    title_gp = gpar(fontsize = 13, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  )
  
)

cairo_pdf("output/07_MS_figures/fig2c_perfect_biomarkers_heatmaps.pdf",
          width = 10.06, height = 10.01)

draw(
  heatmap_bhi + heatmap_chl,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legends = TRUE
)


dev.off()

# Individually:
draw(heatmap_bhi, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
draw(heatmap_chl, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

#----- Figure 5
# PNNL comparison

# Plot perfect biomarkers in all 4 media
plot_df_all_datasets <- readRDS("proc/05_AUROC_biomarker_ID/plot_df_all_datasets.rds")

# define order of proteins so that the two with AUC=1 are at the top 
# (simulated data: the proteins are arbitrary, so keep the order they come in)
ordered_prots <- if (simulated_data) {
  unique(as.character(plot_df_all_datasets$prot_id))
} else {
  c("fig|214092.21.peg.752", "fig|214092.21.peg.757", "fig|214092.21.peg.751",
    "fig|214092.21.peg.1697", "fig|214092.21.peg.4267", "fig|214092.21.peg.248")
}

plot_df_all_datasets$prot_id <- factor(plot_df_all_datasets$prot_id, levels = ordered_prots)


## 4: Plot
prot_plot_list <- levels(plot_df_all_datasets$prot_id)

plots <- list()

for (prot in prot_plot_list) {
  
  prot_df <- plot_df_all_datasets |>
    filter(prot_id == prot)
  
  prot_label <- unique(prot_df$label_wrapped)
  
  p <- ggplot(prot_df, aes(x = log2_dlfq, y = group, fill = group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_swarm(aes(colour = imputed), alpha = 0.6) +
    scale_fill_manual(values = c("LP" = "black", "MP" = "grey")) +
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


# extract a legend from the second plot (has all elements of the key)
leg <- get_legend(plots[[2]] + theme(legend.position = "right"))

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
    plots_no_legend[[6]] 
) + plot_layout(design = lay)

final_plot

plot_with_legend <- (
  plots_no_legend[[1]] + 
    plots_no_legend[[2]] +
    plots_no_legend[[3]] +
    plots_no_legend[[4]] +
    plots_no_legend[[5]] +
    leg
) + plot_layout(design = lay)

plot_with_legend

# save figure with all plots
ggsave(
  "output/07_MS_figures/fig5_perfect_biomarkers_A4_bhi_too.pdf",
  plot = final_plot,
  width = 8.27,
  height = 11.69,
  units = "in"
)

# save figure with legend in place of 6th plot - this will be extracted and 
# added to the above plot

ggsave(
  "output/07_MS_figures/fig5_perfect_biomarkers_legend.pdf",
  plot = plot_with_legend,
  width = 8.27,
  height = 11.69,
  units = "in"
)

##########
# Generate missingness numbers 
# proportion of missing values overall
# Read in tables with NA vals 
dstl_bhi_mq_dlfq_NA_log2 <- readRDS("proc/02_exploratory_data_analysis/dstl_bhi_mq_dlfq_NA_log2.rds")
dstl_chl_mq_dlfq_NA_log2 <- readRDS("proc/02_exploratory_data_analysis/dstl_chl_mq_dlfq_NA_log2.rds")
# Convert matrix to tidytable
bhi_tt <- dstl_bhi_mq_dlfq_NA_log2 |>
  as_tidytable(.keep_rownames = "prot_id")

chl_tt <- dstl_chl_mq_dlfq_NA_log2 |>
  as_tidytable(.keep_rownames = "prot_id")

# Overall missingness
bhi_tt %>%
  pivot_longer(-prot_id, names_to = "sample", values_to = "intensity") %>%
  summarise(prop_missing = mean(is.na(intensity)))

chl_tt %>%
  pivot_longer(-prot_id, names_to = "sample", values_to = "intensity") %>%
  summarise(prop_missing = mean(is.na(intensity)))

# Missingness per group 
# join metadata
bhi_long <- bhi_tt %>%
  pivot_longer(-prot_id, names_to = "sample", values_to = "intensity") %>%
  left_join(meta, by = c("sample" = "sample_id"))

chl_long <- chl_tt %>%
  pivot_longer(-prot_id, names_to = "sample", values_to = "intensity") %>%
  left_join(meta_dstl_chl, by = c("sample" = "sample_id"))

# calculate missingness by group
bhi_long %>%
  group_by(group) %>%
  summarise(prop_missing = mean(is.na(intensity)))

chl_long %>%
  group_by(group) %>%
  summarise(prop_missing = mean(is.na(intensity)))

# protein level missingness per group
# proteins missing per group
bhi_tt_prot_lev <- bhi_tt %>%
  mutate(present_lab = rowSums(!is.na(select(., meta$sample_id[meta$group=="Lab"]))),
         present_wild = rowSums(!is.na(select(., meta$sample_id[meta$group=="Wildtype"])))) %>%
  select(prot_id, present_lab, present_wild)

chl_tt_prot_lev <- chl_tt %>%
  mutate(present_lab = rowSums(!is.na(select(., meta_dstl_chl$sample_id[meta_dstl_chl$group=="Lab"]))),
         present_wild = rowSums(!is.na(select(., meta_dstl_chl$sample_id[meta_dstl_chl$group=="Wildtype"])))) %>%
  select(prot_id, present_lab, present_wild)

# how many times were >7 detected in one group and 0 in the other? 
bhi_tt_prot_lev |>
  filter(present_lab > present_wild) |>
  nrow()
bhi_tt_prot_lev |>
  filter(present_wild > present_lab) |>
  nrow()

chl_tt_prot_lev |>
  filter(present_lab > present_wild) |>
  nrow()

chl_tt_prot_lev |>
  filter(present_wild > present_lab) |>
  nrow()

# Is missingness intensity dependent? 
mean_intensity <- rowMeans(dstl_bhi_log2_minprob_mat, na.rm = TRUE)
n_missing <- rowSums(is.na(dstl_bhi_mq_dlfq_NA_log2))

cor(mean_intensity, n_missing, method = "spearman")

plot(mean_intensity, n_missing,
     xlab = "Mean log2 intensity",
     ylab = "Number of missing values",
     pch = 20, col = rgb(0,0,0,0.3))

mean_intensity_chl <- rowMeans(dstl_chl_log2_minprob_mat, na.rm = TRUE)
n_missing_chl <- rowSums(is.na(dstl_chl_mq_dlfq_NA_log2))

cor(mean_intensity_chl, n_missing_chl, method = "spearman")

plot(mean_intensity_chl, n_missing_chl,
     xlab = "Mean log2 intensity",
     ylab = "Number of missing values",
     pch = 20, col = rgb(0,0,0,0.3))

###############################################################################
# Supplementary files 
###############################################################################
library(writexl)

# Supp 1: DA results for BHI CHL
write_xlsx(
  list(
    BHI = lab_vs_wild_mp_da,
    CHL = lab_vs_wild_mp_da_chl
  ),
  path = "output/07_MS_figures/supplementary_tables/Supp1_lab_vs_wild_minprob_DA.xlsx"
)

# Supp 2: AUC results
da_set_bhi_mp_roc_stats <- readRDS("output/05_auroc_biomarker_ID/da_set_bhi_mp_roc_stats.rds")
da_set_chl_mp_roc_stats <- readRDS("output/05_auroc_biomarker_ID/da_set_chl_mp_roc_stats.rds")
auroc_mp_2955 <- readRDS("output/05_auroc_biomarker_ID/auroc_mp_2955.rds")
auroc_mp_2961 <- readRDS("output/05_auroc_biomarker_ID/auroc_mp_2961.rds")

write_xlsx(
  list(
    BHI = da_set_bhi_mp_roc_stats,
    CHL = da_set_chl_mp_roc_stats,
    PXD002955 = auroc_mp_2955,
    PXD002961 = auroc_mp_2961
  ),
  path = "output/07_MS_figures/supplementary_tables/Supp2_AUC_stats.xlsx"
)

# Supp 3: Functional enrichment results 

# Convert list-columns to strings for writing LeadingEdge to excel
fgsea_GO_bhi_lab_vs_wild_export <- fgsea_GO_bhi_lab_vs_wild %>%
  mutate(leadingEdge = sapply(leadingEdge, function(x) paste(x, collapse = ",")))

fgsea_GO_chl_lab_vs_wild_export <- fgsea_GO_chl_lab_vs_wild %>%
  mutate(leadingEdge = sapply(leadingEdge, function(x) paste(x, collapse = ",")))

fgsea_kegg_bhi_lab_vs_wild_export <- fgsea_kegg_bhi_lab_vs_wild %>%
  mutate(leadingEdge = sapply(leadingEdge, function(x) paste(x, collapse = ",")))

fgsea_kegg_chl_lab_vs_wild_export <- fgsea_kegg_chl_lab_vs_wild %>%
  mutate(leadingEdge = sapply(leadingEdge, function(x) paste(x, collapse = ",")))

# Write to Excel
write_xlsx(
  list(
    GO_BHI = fgsea_GO_bhi_lab_vs_wild_export,
    GO_CHL = fgsea_GO_chl_lab_vs_wild_export,
    KEGG_BHI = fgsea_kegg_bhi_lab_vs_wild_export,
    KEGG_CHL = fgsea_kegg_chl_lab_vs_wild_export
  ),
  path = "output/07_MS_figures/supplementary_tables/Supp3_FGSEA_res.xlsx"
)


# Done 