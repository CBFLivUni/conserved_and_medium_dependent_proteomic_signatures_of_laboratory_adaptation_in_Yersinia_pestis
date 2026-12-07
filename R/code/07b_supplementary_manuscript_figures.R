# Supplementary figures

# load libraries
library(patchwork)
library(ggplot2)
library(matrixStats)
library(cowplot)
library(ggh4x)
library(tidytable)
library(ggdist)
library(ggbeeswarm)

load("output/04_differential_abundance/environment.RData")
load("output/05_auroc_biomarker_ID/environment.rData")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/07b_supp_figures",
            "output/07_MS_figures")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Supplementary Figure 1: Imputation investigation

######################################################################
# A: Mean SD plots
supp_fig1a <- intensity_plot_zero +
  intensity_plot_mp +
  intensity_plot_rf + 
  plot_layout(ncol = 3)

supp_fig1a

ggsave(
  "output/07b_supp_figures/SuppFig1a_MeanSD_Imputation.pdf",
  supp_fig1a,
  width = 12,
  height = 4,
  units = "in"
)

######################################################################
# B: Volcanoes coloured by missingness

# 1: Count non-missing samples per protein
presence_count <- rowSums(dstl_bhi_mq_dlfq_log2 != 0)

# define colour breaks for plotting
presence_breaks <- seq(
  min(presence_count, na.rm = TRUE),
  max(presence_count, na.rm = TRUE), 
  by = 1
)

# define colour scale according to breaks 
presence_scale <- scale_colour_stepsn(
  colours = viridisLite::inferno(length(presence_breaks)),
  breaks = presence_breaks,
  name = "Samples present"
)

# 2: Add presence_count to results table
lab_vs_wild_da <- results_zero |>
  tibble::as_tibble(rownames = "prot_id") |>
  mutate(
    presence_count = presence_count[prot_id], # match counts by protein
    pval_under_05 = adj.P.Val < 0.05
  )


# 3: Volcano plot coloured by presence_count
lab_vs_wild_da_volcano <- ggplot(lab_vs_wild_da, 
                                 aes(x = logFC,
                                     y = -log10(adj.P.Val),
                                     colour = presence_count)) +
  geom_point(alpha = 0.7) +
  presence_scale +
  labs(colour = "Samples Present",
       x = "log2 Fold Change",
       y = "-log10 adjusted P value") +
  theme_bw_black(base_size = 14) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("Zero imputed")


# Repeat with RF imputed values 
lab_vs_wild_rf_da <- results_rf |>
  tibble::as_tibble(rownames = "prot_id") |>
  mutate(
    presence_count = presence_count[prot_id],
    pval_under_05 = adj.P.Val < 0.05
  )

lab_vs_wild_rf_da_volcano <- ggplot(lab_vs_wild_rf_da, 
                                    aes(x = logFC, 
                                        y = -log10(adj.P.Val),
                                        colour = presence_count)) +
  geom_point(alpha = 0.7) +
  presence_scale +
  labs(colour = "Samples Present",
       x = "log2 Fold Change",
       y = "-log10 adjusted P value") +
  theme_bw_black(base_size = 14) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("Random forest imputed")

# Repeat with MP imputed values 
lab_vs_wild_mp_da <- results_mp |>
  tibble::as_tibble(rownames = "prot_id") |>
  mutate(
    presence_count = presence_count[prot_id],
    pval_under_05 = adj.P.Val < 0.05
  )

lab_vs_wild_mp_da_volcano <- ggplot(lab_vs_wild_mp_da,
                                    aes(x = logFC, 
                                        y = -log10(adj.P.Val), 
                                        colour = presence_count)) +
  geom_point(alpha = 0.7) +
  presence_scale +
  labs(colour = "Samples Present",
       x = "log2 Fold Change",
       y = "-log10 adjusted P value") +
  theme_bw_black(base_size = 14) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", colour = "grey40") +
  ggtitle("MinProb imputed")

final_volcano <- (
  lab_vs_wild_da_volcano +
    lab_vs_wild_mp_da_volcano +
    lab_vs_wild_rf_da_volcano
) + plot_layout(
  ncol = 3,
  guides = "collect"
) &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.key.width = unit(0.9, "cm"),
    legend.key.height = unit(0.4, "cm"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  ) &
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE
    )
  )

final_volcano

ggsave(
  "output/07b_supp_figures/SuppFig1B_Volcanoes_Imputation.pdf",
  final_volcano,
  width = 12,
  height = 5,
  units = "in"
)

#############################################################################
# Supp Fig 1C: Sign flips
# ID sig DA proteins from zero MVI analysis 
# Identify proteins significant in zero-imputed analysis
zero_sig <- lab_vs_wild_da |>
  filter(pval_under_05) |>
  select(prot_id, logFC) |>
  rename(logFC_zero = logFC)

# Join RF and MinProb results
zero_vs_other <- zero_sig |>
  left_join(
    lab_vs_wild_rf_da |> select(prot_id, logFC, pval_under_05),
    by = "prot_id"
  ) |>
  rename(
    logFC_rf = logFC,
    sig_rf   = pval_under_05
  ) |>
  left_join(
    lab_vs_wild_mp_da |> select(prot_id, logFC, pval_under_05),
    by = "prot_id"
  ) |>
  rename(
    logFC_mp = logFC,
    sig_mp   = pval_under_05
  ) |>
  mutate(
    flip_rf = sign(logFC_zero) != sign(logFC_rf),
    flip_mp = sign(logFC_zero) != sign(logFC_mp),
    rf_sig  = sig_rf %in% TRUE
  )



# Plots 
# Zero v rf 
p_zero_vs_rf <- ggplot(zero_vs_other) +
  geom_segment(
    aes(x = prot_id, xend = prot_id,
        y = logFC_zero, yend = logFC_rf,
        alpha = flip_rf),
    colour = "darkgrey",
    linewidth = 0.5
  ) +
  geom_point(
    aes(x = prot_id, y = logFC_zero,
        colour = "Zero",
        shape = rf_sig,
        alpha = flip_rf),
    size = 2.5
  ) +
  geom_point(
    aes(x = prot_id, y = logFC_rf,
        colour = "MP/RF",
        shape = rf_sig,
        alpha = flip_rf),
    size = 2.5
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.05), guide = "none") +
  scale_colour_manual(
    values = c("Zero" = "blue", "MP/RF" = "red3"),
    name = "Imputation",
    guide = guide_legend(nrow = 1)
  ) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1),
    name = "Significant in Both",
    guide = guide_legend(nrow = 1)
  ) +
  coord_flip() +
  labs(
    title = "Zero vs RF",
    x = NULL,
    y = "log2 fold-change"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

# Zero vs Minprob
p_zero_vs_mp <- ggplot(zero_vs_other) +
  geom_segment(
    aes(
      x = prot_id, xend = prot_id,
      y = logFC_zero, yend = logFC_mp,
      alpha = flip_mp
    ),
    colour = "darkgrey",
    linewidth = 0.5
  ) +
  geom_point(
    aes(x = prot_id, y = logFC_zero,
        colour = "Zero",
        alpha = flip_mp),
    shape = 1,          # filled
    size = 2.5
  ) +
  geom_point(
    aes(x = prot_id, y = logFC_mp,
        colour = "MP/RF",
        alpha = flip_mp),
    shape = 1,           # hollow
    size = 2.5,
    stroke = 0.8
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.05), guide = "none") +
  scale_colour_manual(
    values = c("Zero" = "blue", "MP/RF" = "red3"),
    name = "Imputation"
  ) +
  coord_flip() +
  labs(
    title = "Zero vs MinProb",
    x = NULL,
    y = "log2 fold-change"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none"
  )


# Combine panels with shared legend
legend <- cowplot::get_legend(
  p_zero_vs_rf +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text  = element_text(size = 9)
    ) +
    guides(
      colour = guide_legend(title.position = "top", nrow = 1),
      shape = guide_legend(title.position = "top", nrow = 1)
    )
)

supp_fig_flips <- (
  p_zero_vs_mp +
    (p_zero_vs_rf + theme(legend.position = "none"))
  
) /
  legend +
  plot_layout(heights = c(1, 0.18))

ggsave(
  "output/07b_supp_figures/SuppFig1C_SignFlips_Imputation.pdf",
  supp_fig_flips,
  width = 4.5,
  height = 5.8,
  units = "in"
)

# Figure 2
# Boxplots of the sign flipped that remained sig in rf
# Plot mp, rf and zero side by side for comparison

# need to: increase text 
# order methods 
problem_rf_sig_plot_df$method <- factor(
  problem_rf_sig_plot_df$method,
  levels = c("zero", "mp", "rf"),
  labels = c("Zero", "MinProb", "Random forest")
)

# rename groups 
problem_rf_sig_plot_df <- problem_rf_sig_plot_df |>
  mutate(group = case_when(
    group == "Lab" ~ "LP",
    group == "Wildtype" ~ "MP"
  ))

ggplot(problem_rf_sig_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  
  scale_fill_manual(values = c("LP" = "black", "MP" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  
  facet_grid(
    rows = vars(protein),
    cols = vars(method),
    scales = "free_x",
    switch = "y") +
  
  labs(x = NULL, y = NULL) +
  
  theme_bw_black(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    legend.position = "bottom",
    
    strip.placement = "outside",
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 11)
  )

ggsave("output/07b_supp_figures/SuppFig2_signflip_boxplots_RF.pdf",
       width = 8.3, height = 11.7, units = "in")


# Also plot the 6 sign flips in MP (not significant)
problem_mp_plot_df$method <- factor(
  problem_mp_plot_df$method,
  levels = c("zero", "mp", "rf"),
  labels = c("Zero", "MinProb", "Random forest")
)

problem_mp_plot_df <- problem_mp_plot_df |>
  mutate(group = case_when(
    group == "Lab" ~ "LP",
    group == "Wildtype" ~ "MP"
  ))

ggplot(problem_mp_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  
  scale_fill_manual(values = c("LP" = "black", "MP" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  
  facet_grid(
    rows = vars(protein),
    cols = vars(method),
    scales = "free_x",
    switch = "y") +
  
  labs(x = NULL, y = NULL) +
  
  theme_bw_black(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    legend.position = "bottom",
    
    strip.placement = "outside",
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 11)
  )

ggsave("output/07b_supp_figures/SuppFig3_signflip_boxplots_MP.pdf",
       width = 8.3, height = 11.7, units = "in")

############################################################################
# Final supp figures: boxplots of the 49 perfect biomarkers 

# Function to build protein panel
make_protein_panel <- function(df, prot) {
  
  sub <- df %>% filter(prot_id == prot)
  title <- unique(sub$label_wrapped)
  
  ggplot(sub, aes(x = log2_dlfq, y = group, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(aes(color = imputed), width = 0.15, size = 1, alpha = 0.6) +
    
    facet_wrap(~ dataset, ncol = 2, scales = "free_x") +
    
    scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey"),
                      labels = c("Lab" = "LP", "Wildtype" = "MP")) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
    scale_x_continuous(
      breaks = scales::pretty_breaks(n=4)
      #labels = scales::label_number(accuracy = 0.5)
    ) +
    
    labs(title = title, x = NULL, y = NULL) +
    
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      #legend.position = "none",
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      panel.spacing.x = unit(1, "lines")
    )
}

# Same direction (BHI and CHL)
protein_panels<- lapply(plot_list_same_direction_up, function(p) {
  make_protein_panel(plot_df_perf_markers, p)
})

# extract a global legend
legend <- get_legend(
  protein_panels[[2]] +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 11),
      legend.text  = element_text(size = 10)
    )
)

# remove legend from individual plots
protein_panels <- lapply(protein_panels, function(p) {
  p + theme(legend.position = "none")
})

# build pages with legend row
page1_main <- wrap_plots(protein_panels[1:10], ncol = 2)
page2_main <- wrap_plots(protein_panels[11:14], ncol = 2)

page1 <- page1_main / legend + plot_layout(heights = c(1, 0.08))
page2 <- page2_main / legend + plot_layout(heights = c(1, 0.08))


ggsave("output/07b_supp_figures/SuppFig4_pg1_PerfectBiomarkers_up.pdf",
       page1,
       width = 8.5,
       height = 11.5,
       units = "in")

ggsave("output/07b_supp_figures/SuppFig4_pg2_PerfectBiomarkers_up.pdf",
       page2,
       width = 8.5,
       height = 4.6,
       units = "in")

# Repeat for same direction, down in lab
protein_panels<- lapply(plot_list_same_direction_down, function(p) {
  make_protein_panel(plot_df_perf_markers, p)
})


# remove legend from individual plots
protein_panels <- lapply(protein_panels, function(p) {
  p + theme(legend.position = "none")
})

# build pages with legend row
page1_main <- wrap_plots(protein_panels[1:6], ncol = 2)

page1 <- page1_main / legend + plot_layout(heights = c(1, 0.08))


ggsave("output/07b_supp_figures/SuppFig4_pg2_PerfectBiomarkers_down.pdf",
       page1,
       width = 8.5,
       height = 6.9,
       units = "in")



# Repeat for up in bhi 
protein_panels<- lapply(plot_list_up_bhi, function(p) {
  make_protein_panel(plot_df_perf_markers, p)
})


# remove legend from individual plots
protein_panels <- lapply(protein_panels, function(p) {
  p + theme(legend.position = "none")
})

# build pages with legend row
page1_main <- wrap_plots(protein_panels[1:10], ncol = 2)
page2_main <- wrap_plots(protein_panels[11:14], ncol = 2)

page1 <- page1_main / legend + plot_layout(heights = c(1, 0.08))
page2 <- page2_main / legend + plot_layout(heights = c(1, 0.08))


ggsave("output/07b_supp_figures/SuppFig5_pg1_PerfectBiomarkers.pdf",
       page1,
       width = 8.5,
       height = 11.5,
       units = "in")

ggsave("output/07b_supp_figures/SuppFig5_pg2_PerfectBiomarkers.pdf",
       page2,
       width = 8.5,
       height = 4.6,
       units = "in")

# Repeat for down in BHI
protein_panels<- lapply(plot_list_down_bhi, function(p) {
  make_protein_panel(plot_df_perf_markers, p)
})

# remove legend from individual plots
protein_panels <- lapply(protein_panels, function(p) {
  p + theme(legend.position = "none")
})

# build pages with legend row
page1_main <- wrap_plots(protein_panels[1:10], ncol = 2)
page2_main <- wrap_plots(protein_panels[11:15], ncol = 2)

page1 <- page1_main / legend + plot_layout(heights = c(1, 0.08))
page2 <- page2_main / legend + plot_layout(heights = c(1, 0.08))


ggsave("output/07b_supp_figures/SuppFig6_pg1_PerfectBiomarkers_down_in_bhi.pdf",
       page1,
       width = 8.5,
       height = 11.5,
       units = "in")

ggsave("output/07b_supp_figures/SuppFig6_pg2_PerfectBiomarkers_down_in_bhi.pdf",
       page2,
       width = 8.5,
       height = 6.9,
       units = "in")

#######################################################################
# Additional supp figure - detected prots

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

