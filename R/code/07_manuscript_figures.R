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

load("output/02_exploratory_data_analysis/environment.RData")
load("output/04_differential_abundance/environment.RData")
load("output/05_auroc_biomarker_ID/environment.rData")
load("output/06_functional_enrichment/environment.RData")

# specify directory to save figures
if (!dir.exists("output/07_MS_figures")) {
  dir.create("output/07_MS_figures")
}


# Define colour palette
bhi_pal <- c(
  "Lab" = "#0F425C",
  "Wildtype" = "#7FB3C8"
)

chl_pal <- c(
  "Lab" = "#7F3B08",
  "Wildtype" = "#D9A774"
)

# how many uniwue proteins in BHI
length(unique(dstl_bhi_mq_dlfq_log2_long$prot_id))
# how many uniqie in CHL
length(unique(dstl_chl_mq_dlfq_log2_long$prot_id))

# Plot protein concentration per sample per media type
# **** we will need data from Stu Armstrong for this 

# Figure 1C
# Plot the number of detectable proteins
# Combine bhi and chl into one df for plotting 

combined_nprots <- bind_rows(
  dstl_bhi_mq_dlfq_log2_long |> mutate(media = "BHI"),
  dstl_chl_mq_dlfq_log2_long |> mutate(media = "CHL")
) |>
  filter(log2_dlfq > 0) |>
  summarise(n_prots = mean(n_distinct(prot_id)), 
            .by = c(sample_id, group, media))

# plot, facetted by media type
ggplot(combined_nprots, aes(x = group, y = n_prots)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
  geom_quasirandom(size = 1.2, alpha = 0.8, width = 0.18) +
  facet_wrap(~ media, nrow = 1, scales = "fixed") +
  coord_cartesian(ylim = c(1000, 1600)) +
  labs(x = NULL, y = "No. of detectable proteins") +
  theme_bw_black(base_size = 12) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 12)
  )

ggsave("output/07_MS_figures/fig1a_det_prots.png",
       width = 5, height = 2.75, 
       dpi = 300)

# for results section:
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


# # plot PCAs - not normalised 

# Create a combined factor for legend
meta$legend_group <- paste("BHI", meta$group, sep = ": ")
meta_dstl_chl$legend_group <- paste("CHL", meta_dstl_chl$group, sep = ": ")

# define colour palettes
bhi_pal_legend <- c(
  "BHI: Lab" = "#0F425C",
  "BHI: Wildtype" = "#7FB3C8"
)

chl_pal_legend <- c(
  "CHL: Lab" = "#7F3B08",
  "CHL: Wildtype" = "#D9A774"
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
  labs(fill = NULL)


pca_dstl_chl_log2_minprob_pc1_pc2 <- pca_scatter(
  pca_dstl_chl_log2_minprob, meta_dstl_chl,
  group = "legend_group", pc = c(1, 2)) +
  scale_fill_manual(values = combined_pal) +
  scale_colour_manual(values = combined_pal) +
  labs(fill = NULL)

# Combine plots side by side 
(pca_dstl_bhi_log2_minprob_pc1_pc2 + pca_dstl_chl_log2_minprob_pc1_pc2) +
  plot_layout(guides = "collect") &
  theme_bw_black(base_size = 12) &
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    aspect.ratio = 1
  ) 

ggsave("output/07_MS_figures/fig1d_pca.png",
       width = 7, height = 4,
       dpi = 600)


# ---- Figure 2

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
  cat.cex = 2.2,
  #cat.fontface = "bold",
  cat.fontfamily = "Helvetica",
  
  # Cat name positions
  #cat.pos = c(-20, 20),  # left/right category text angles
  cat.dist = c(0.1, 0.1),  # distance *away* from circles (increase if still too close)
  
  # Numbers inside diagram
  # Numbers inside the diagram
  cex = 2.4,
  fontfamily = "Helvetica",
  fontface = "bold",
  
  # General appearance
  margin = 0.1

)

# View it
grid.newpage()
grid.draw(venn.plot)

# Save it
png("output/07_MS_figures/fig2_venn_bhi_chl.png", width = 2000, height = 2000, res = 300)
grid.newpage()
grid.draw(venn.plot)
dev.off()



## Volcanoes 
# BHI
lab_vs_wild_mp_da <- results_mp |>
  tibble::as_tibble(rownames = "prot_id") |>
  mutate(
    pval_under_05 = adj.P.Val < 0.05
  )

lab_vs_wild_mp_da_volcano <- ggplot(lab_vs_wild_mp_da,
                                    aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(fill = pval_under_05),
             alpha = 0.6,
             shape = 21,
             colour = "white",
             stroke = 0.01,
             size = 1.5) +
  scale_fill_manual(values = c("black", "dodgerblue4")) +
  theme_bw_black(base_size = 10) +
  theme(legend.position = "none") +
  labs(x = expression(Log[2]~fold~change),
       y = expression("−"*Log[10]*"(p-value)")
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("BHI")


lab_vs_wild_mp_da_chl_volcano <- ggplot(lab_vs_wild_mp_da_chl,
                                    aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(fill = pval_under_05),
             alpha = 0.6,
             shape = 21,
             colour = "white",
             stroke = 0.01,
             size = 1.5) +
  scale_fill_manual(values = c("black", "dodgerblue4")) +
  theme_bw_black(base_size = 10) +
  theme(legend.position = "none") +
  labs(x = expression(Log[2]~fold~change),
       y = expression("−"*Log[10]*"(p-value)")
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("CHL")

lab_vs_wild_mp_da_volcano + lab_vs_wild_mp_da_chl_volcano

ggsave("output/07_MS_figures/fig2a_volcanoes.png",
       width = 5, height = 2.75,
       dpi = 300)


# -------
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
  select(prot_id, label_wrapped)

# Extract and annotate both matrices
prep_mat <- function(mat, annot_tbl) {
  mat |>
    as.data.frame() |>
    rownames_to_column("prot_id") |>
    left_join(annot_tbl, by = "prot_id") |>
    select(-prot_id) |>
    column_to_rownames("label_wrapped") |>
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
  border = TRUE
)

ha_chl <- HeatmapAnnotation(
  Group = meta_dstl_chl$legend_group,
  col = list(Group = chl_pal_legend),
  border = TRUE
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
  row_names_gp = gpar(fontsize = 12),
  show_column_names = FALSE,
  show_row_dend = FALSE,
  row_names_max_width = unit(17, "cm"),
  column_title = NULL,
  row_title = NULL,
  heatmap_legend_param = list(
    title = "Scaled abundance",
    at = c(-abs_max, 0, abs_max),
    labels = c(paste0("≤", round(-abs_max, 1)), "0", paste0("≥", round(abs_max, 1)))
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
  row_names_gp = gpar(fontsize = 12),
  show_column_names = FALSE,
  show_row_dend = FALSE,
  row_names_max_width = unit(17, "cm"),
  column_title = NULL,
  row_title = NULL,
  heatmap_legend_param = list(
    title = "Scaled abundance",
    at = c(-abs_max, 0, abs_max),
    labels = c(paste0("≤", round(-abs_max, 1)), "0", paste0("≥", round(abs_max, 1)))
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

###############################################################################
# Figure 3: Functional enrichment 
###############################################################################

# in 06_functional_enrichment


###############################################################################
# Figure 4: PNNL datasets
###############################################################################

# Generate some numbers - how many proteins per pnnl dataset? Whats the overlap with
# BHI/CHL? 

nrow(PXD002955_mp_log2_df) # 696
nrow(PXD002961_mp_log2_df) # 694

# how many intersect with BHI?
# pull all detected prot ids 
PXD002955_prots <- brc_PXD002955_mq_dlfq_log2_long |>
  select(prot_id) |>
  unique() |>
  pull()

PXD002961_prots <- brc_PXD002961_mq_dlfq_log2_long |>
  select(prot_id) |>
  unique() |>
  pull()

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

##########
# Generate missingness numbers 
# proportion of missing values overall

# Convert matrix to tidytable
bhi_tt <- dstl_bhi_mq_dlfq_NA_log2 |>
  as_tidytable(.keep_rownames = "prot_id")

chl_tt <- dstl_chl_log2_NA |>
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
mean_intensity <- rowMeans(dstl_bhi_mq_dlfq_log2, na.rm = TRUE)
n_missing <- rowSums(is.na(dstl_bhi_mq_dlfq_NA_log2))

cor(mean_intensity, n_missing, method = "spearman")

plot(mean_intensity, n_missing,
     xlab = "Mean log2 intensity",
     ylab = "Number of missing values",
     pch = 20, col = rgb(0,0,0,0.3))

mean_intensity_chl <- rowMeans(dstl_chl_mq_dlfq_log2, na.rm = TRUE)
n_missing_chl <- rowSums(is.na(dstl_chl_log2_NA))

cor(mean_intensity_chl, n_missing_chl, method = "spearman")

plot(mean_intensity_chl, n_missing_chl,
     xlab = "Mean log2 intensity",
     ylab = "Number of missing values",
     pch = 20, col = rgb(0,0,0,0.3))

###############################################################################
# Supplementary files 
###############################################################################
library(writexl)

# Specify directory for supplementary tables
if(!file.exists("output/07_MS_figures/supplementary_tables")){
  dir.create("output/07_MS_figures/supplementary_tables")
}

# Supp 1: DA results for BHI CHL
write_xlsx(
  list(
    BHI = lab_vs_wild_mp_da,
    CHL = lab_vs_wild_mp_da_chl
  ),
  path = "output/07_MS_figures/supplementary_tables/Supp1_lab_vs_wild_minprob_DA.xlsx"
)

# Supp 2: AUC results
da_set_mp_roc_stats
da_set_chl_mp_roc_stats
auroc_mp_2955
auroc_mp_2961

write_xlsx(
  list(
    BHI = da_set_mp_roc_stats,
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