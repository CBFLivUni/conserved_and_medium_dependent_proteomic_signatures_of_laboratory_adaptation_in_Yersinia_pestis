## Clear environment
rm(list = ls())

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
library(ggforce)
library(patchwork)
library(beeswarm)
library(matrixStats)

# Resolve conflicts 
conflicts_prefer(tidytable::filter)
conflicts_prefer(tidytable::`%in%`)

# Import useful functions and dataframes
source("code/00_functions.R")
load("output/02_exploratory_data_analysis/environment.RData")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/04_differential_abundance",
            "proc/04_differential_abundance")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# read in rf imputed dfs
dstl_bhi_log2_rf_df <- fread("output/03_imputation/bhi_70_random_forest_log2.csv")

# read in minprob imputed df
dstl_bhi_log2_minprob_df <- fread("output/03_imputation/bhi_70_minprob_log2.csv")

# Set theme 
theme_set(theme_bw_black(base_size = 12))

# Colourblind-friendly palette
col_palette <- as.vector(palette.colors())

# DSTL_BHI ####
# We will compare zero-imputed, minProb-imputed and random-forest imputed 
# log2-transformed values

# Confirm data is in matrix format and numeric
### Zero imputed
is.matrix(dstl_bhi_mq_dlfq_log2) # True
is.numeric(dstl_bhi_mq_dlfq_log2) # True

### rf imputed
is.matrix(dstl_bhi_log2_rf_df) # False 
is.numeric(dstl_bhi_log2_rf_df) # False 

# Convert rf_meta to numeric matrix 
dstl_bhi_log2_rf_mat <- data.matrix(dstl_bhi_log2_rf_df[,-1])
# Reassign row names
rownames(dstl_bhi_log2_rf_mat) <- dstl_bhi_log2_rf_df[[1]]

# convert to numeric 
mode(dstl_bhi_log2_rf_mat) <- "numeric"

### MinProb imputed 
is.matrix(dstl_bhi_log2_minprob_df) # False
is.numeric(dstl_bhi_log2_minprob_df) # False

# Convert minprob to numeric matrix
dstl_bhi_log2_minprob_mat <- data.matrix(dstl_bhi_log2_minprob_df[,-1])
rownames(dstl_bhi_log2_minprob_mat) <- dstl_bhi_log2_minprob_df[[1]]
mode(dstl_bhi_log2_minprob_mat) <- "numeric"

# save for plotting
saveRDS(dstl_bhi_log2_minprob_mat, 
        "proc/04_differential_abundance/dstl_bhi_log2_minprob_mat.rds")

## Mean-SD plots of log2 dLFQ intensities ####
# Check order of samples by column in each matrix matches metadata - should return TRUE
identical(colnames(dstl_bhi_log2_rf_mat), meta$sample_id)
identical(colnames(dstl_bhi_mq_dlfq_log2), meta$sample_id)
identical(colnames(dstl_bhi_log2_minprob_mat), meta$sample_id)

### Zero imputed ####
df_zero <- data.frame(
  mean = rowMeans(dstl_bhi_mq_dlfq_log2, na.rm = TRUE),
  sd   = rowSds(dstl_bhi_mq_dlfq_log2, na.rm = TRUE)
)

## RF-imputed
df_rf <- data.frame(
  mean = rowMeans(dstl_bhi_log2_rf_mat, na.rm = TRUE),
  sd   = rowSds(dstl_bhi_log2_rf_mat, na.rm = TRUE)
)

## MinProb-imputed
df_mp <- data.frame(
  mean = rowMeans(dstl_bhi_log2_minprob_mat, na.rm = TRUE),
  sd   = rowSds(dstl_bhi_log2_minprob_mat, na.rm = TRUE)
)

# Define a reusable plotting function
mean_sd_plot <- function(df, title) {
  ggplot(df, aes(mean, sd)) +
    geom_point(alpha = 0.3, size = 0.6) +
    labs(
      x = "Mean log2 dLFQ intensity",
      y = "Standard deviation",
      title = title
    ) +
    theme_bw(base_size = 14) #+
  # theme(
  #   plot.title = element_text(size = 14, face = "bold"),
  #   axis.title = element_text(size = 12)
  #)
}

# Make plots
intensity_plot_zero <- mean_sd_plot(
  df_zero,
  "Zero imputed"
)

# Zero = proteins with lower mean intensity have higher deviation 
# Can try to account for this with eBayes(trend=T)

intensity_plot_rf <- mean_sd_plot(
  df_rf,
  "Random forest imputed"
)

# RF MVI has significantly improved the high variance of lower mean values 
# Is it overly fixing things? 
intensity_plot_mp <- mean_sd_plot(
  df_mp,
  "MinProb imputed"
)

# MinProb is a good middleground - doesn't overly fix the lower vals


# Run DA analysis on all and compare

##############################################################################
## Differential abundance analysis - Limma ####

# Define contrast we are interested in (lab v wild)
condition <- factor(meta$group, levels = c("Wildtype", "Lab"))
design <- model.matrix(~condition)

### Zero imputed ####
# Fit model (use lab column for lab v wild contrast)
fit <- lmFit(dstl_bhi_mq_dlfq_log2, design)
fit <- eBayes(fit)

# Extract stats for lab vs wild
results_zero <- topTable(fit, coef = "conditionLab", number = Inf)
lab_vs_wild_da <- results_zero |>
  as_tidytable(.keep_rownames = "prot_id") |> 
  mutate(pval_under_05 = if_else(adj.P.Val < 0.05, TRUE, FALSE)) |> 
  arrange(adj.P.Val)

# Visualise with volcano plot 
volcano(lab_vs_wild_da)

# N.B. adding robust=TRUE and trend=TRUE somewhat mitigates the flat 
# bowl shape of the volcano - don't include here to enable direct comparison

### RF imputed ####
fit <- lmFit(dstl_bhi_log2_rf_mat, design)
fit <- eBayes(fit)

# Extract stats for lab vs wild 
results_rf <- topTable(fit, coef = "conditionLab", number = Inf)
lab_vs_wild_rf_da <- results_rf |>
  as_tidytable(.keep_rownames = "prot_id") |>
  mutate(pval_under_05 = if_else(adj.P.Val < 0.05, TRUE, FALSE)) |>
  arrange(adj.P.Val)

volcano(lab_vs_wild_rf_da)

### MinProb imputed ####
fit <- lmFit(dstl_bhi_log2_minprob_mat, design)
fit <- eBayes(fit)

results_mp <- topTable(fit, coef = "conditionLab", number = Inf)
lab_vs_wild_mp_da <- results_mp |>
  as_tidytable(.keep_rownames = "prot_id") |>
  mutate(pval_under_05 = if_else(adj.P.Val < 0.05, TRUE, FALSE)) |>
  arrange(adj.P.Val)

volcano(lab_vs_wild_mp_da)

saveRDS(lab_vs_wild_mp_da, "proc/04_differential_abundance/lab_vs_wild_mp_da.rds")

# Compare all the 3 imputations ####
# Define DA sets 
da_sets <- list(
  zero = lab_vs_wild_da[pval_under_05 == TRUE, prot_id],
  randomforest = lab_vs_wild_rf_da[pval_under_05 == TRUE, prot_id],
  minProb = lab_vs_wild_mp_da[pval_under_05 == TRUE, prot_id]
)

# Number of DA proteins per set 
map_int(da_sets, length)

combn(names(da_sets),2, function(x){
  len <- length(intersect(da_sets[[x[1]]], da_sets[[x[2]]]))
  data.frame(method1 = x[1], method2 = x[2], n_overlap = len)
}, simplify = FALSE) |>
  bind_rows()


# Repeat with zero and minprob only 
da_sets <- list(
  zero = lab_vs_wild_da[pval_under_05 == TRUE, prot_id],
  minProb = lab_vs_wild_mp_da[pval_under_05 == TRUE, prot_id]
)

venn.plot <- venn.diagram(
  x = da_sets,
  filename = NULL,
  scaled = TRUE,   # makes it proportional
  fill = c("skyblue", "orange"),
  alpha = 1
)

grid.newpage()
grid.draw(venn.plot)

## Explore whether imputation is switching the directionality of logFC values 

# 1. Filter proteins that were significantly DA in zero imputed analysis
#.   and pull logFC vals 
zero <- lab_vs_wild_da |>
  filter(pval_under_05 == TRUE) |>
  select(prot_id, logFC) |>
  rename(logFC_zero = logFC)

# pull prot_ids to filter against other imputed sets
sig_prots <- zero |>
  pull(prot_id)

# 2. Pull logfc vals of zero sig prots for the other two imputation methods 
# a) random forest imputed 

# join to zero imputed table 
zero_v_rf_flips <- zero |>
  left_join(lab_vs_wild_rf_da |> select(prot_id, logFC, pval_under_05), by = "prot_id") |>
  rename(logFC_rf = logFC, 
         sig_rf = pval_under_05) |>
  mutate(flips = sign(logFC_zero) != sign(logFC_rf))

# Plot 
zero_v_rf_flips_plot <- ggplot(zero_v_rf_flips) +
  geom_segment(aes(x = prot_id, xend = prot_id,
                   y = logFC_zero, yend = logFC_rf,
                   alpha = flips), color = "darkgrey", linewidth = 0.75) +
  geom_point(aes(x = prot_id, y = logFC_zero, alpha = flips, color = "Zero"),
             size = 2.5) +
  geom_point(aes(x = prot_id, y = logFC_rf, alpha = flips, color = "RF"),
             size = 2.5) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.04)) +
  scale_colour_manual(values = c("Zero" = "blue", "RF" = "red3"),
                      name = "Imputation") +
  coord_flip() +
  labs(x = NULL, y = "log2 fold-change",
       title = "Zero vs RF imputed") +
  theme_bw(base_size = 16) + 
  theme(legend.position = "top", 
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

# filter to sig in rf only 
zero_v_rf_sig_flips <- zero_v_rf_flips |>
  filter(flips & sig_rf)

zero_v_rf_sig_flips_plot <- ggplot(zero_v_rf_sig_flips) +
  geom_segment(aes(x = prot_id, xend = prot_id,
                   y = logFC_zero, yend = logFC_rf), color = "darkgrey", linewidth = 1) +
  geom_point(aes(x = prot_id, y = logFC_zero, colour = "Zero"),
             size = 4) +
  geom_point(aes(x = prot_id, y = logFC_rf, colour = "RF"),
             size = 4) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  scale_colour_manual(values = c("Zero" = "blue", "RF" = "red3"),
                      name = "Imputation") +
  coord_flip() +
  labs(x = NULL, y = "log2 fold-change",
       title = "Zero vs RF imputed") +
  theme_bw(base_size = 16) + 
  theme(legend.position = "top")


# b) minprob imputed 
# join to zero imputed 
zero_v_mp_flips <- zero |>
  left_join(lab_vs_wild_mp_da |> select(prot_id, logFC, pval_under_05), by = "prot_id") |>
  rename(logFC_mp = logFC,
         sig_mp = pval_under_05) |>
  mutate(flips = sign(logFC_zero) != sign(logFC_mp))

# Plot 
zero_v_mp_flips_plot <- ggplot(zero_v_mp_flips) +
  geom_segment(aes(x = prot_id, xend = prot_id,
                   y = logFC_zero, yend = logFC_mp,
                   alpha = flips), color = "darkgrey", linewidth = 0.75) +
  geom_point(aes(x = prot_id, y = logFC_zero, alpha = flips, colour = "Zero"),
             size = 2.5) +
  geom_point(aes(x = prot_id, y = logFC_mp, alpha = flips, colour = "MinProb"),
             size = 2.5) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.04)) +
  scale_colour_manual(values = c("Zero" = "blue", "MinProb" = "red3"), 
                      name = "Imputation") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  coord_flip() +
  labs(x = NULL, y = "log2 fold-change",
       title = "Zero vs MinProb imputed") +
  theme_bw(base_size = 14) + 
  theme(legend.position = "top", 
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

# Note none are significant in MP


# c) Also compare RF to Minprob
rf_v_mp_flips <- lab_vs_wild_rf_da |>
  select(prot_id, logFC, pval_under_05) |>
  rename(logFC_rf = logFC,
         sig_rf   = pval_under_05) |>
  left_join(lab_vs_wild_mp_da |> select(prot_id, logFC, pval_under_05),
            by = "prot_id") |>
  rename(logFC_mp = logFC,
         sig_mp   = pval_under_05) |>
  filter(sig_rf | sig_mp) |>
  mutate(flips = sign(logFC_rf) != sign(logFC_mp))


# Summarise flips between all 3 
zero_rf_summary <- zero_v_rf_flips |>
  summarise(methods = "Zero vs RF",
            n_flips = sum(flips, na.rm = TRUE),
            n_flips_and_sig = sum(flips & sig_rf, na.rm = TRUE),
            n_total = .N,
            .by = NULL)

zero_mp_summary <- zero_v_mp_flips |>
  summarise(methods = "Zero vs MinProb",
            n_flips = sum(flips, na.rm = TRUE),
            n_flips_and_sig = sum(flips & sig_mp, na.rm = TRUE),
            n_total = .N,
            .by = NULL)

rf_mp_summary <- rf_v_mp_flips |>
  summarise(methods = "RF vs MinProb",
            n_flips = sum(flips, na.rm = TRUE),
            n_flips_and_sig = sum(flips & sig_mp, na.rm = TRUE),
            n_total = .N,
            .by = NULL)

flip_summary <- bind_rows(zero_rf_summary, zero_mp_summary, rf_mp_summary)

flip_summary

## Extract "problem proteins" and plot boxplots 

# produce long combined df of all imputations for plotting 
implist <- list(
  zero        = dstl_bhi_mq_dlfq_log2,
  rf          = dstl_bhi_log2_rf_mat,
  mp          = dstl_bhi_log2_minprob_mat
)

imputations_df_long <- combine_imputations(dstl_bhi_mq_dlfq_NA_log2, implist)

# add group info 
imputations_df_long <- imputations_df_long |>
  left_join(meta[,sample_id,group], by = "sample_id")


# First lets look at the 46 proteins that flipped between zero and rf
problem_prots_rf <- zero_v_rf_flips |>
  filter(flips) |>
  pull(prot_id)

problem_rf_plot_df <- imputations_df_long |>
  filter(protein %in% problem_prots_rf)  

ggplot(problem_rf_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 4, page = 1, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

ggplot(problem_rf_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 4, page = 2, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

ggplot(problem_rf_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 4, page = 3, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

# narrow to the 10 that were sig DA in both zero and rf
problem_prots_rf_sig <- zero_v_rf_flips |>
  filter(flips & sig_rf) |>
  pull(prot_id)

problem_rf_sig_plot_df <- imputations_df_long |>
  filter(protein %in% problem_prots_rf_sig)  


ggplot(problem_rf_sig_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 6, page = 1, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

ggplot(problem_rf_sig_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7, ) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 5, page = 2, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

# Now those that flipped between zero and minprob - there were 6 total 
problem_prots_mp <- zero_v_mp_flips |>
  filter(flips) |>
  pull(prot_id)

problem_mp_plot_df <- imputations_df_long |>
  filter(protein %in% problem_prots_mp)  

ggplot(problem_mp_plot_df, aes(x = as.numeric(value), y = group, fill = group)) +
  geom_boxplot() +
  geom_swarm(aes(color = imputed), alpha = 0.7) +
  scale_fill_manual(values = c("Lab" = "black", "Wildtype" = "grey")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  facet_wrap_paginate(~ protein + method, ncol = 3, nrow = 6, page = 1, scales = "free_x") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank())

# A final comparison - t statistic distribution 
# Bind the t statistics from the three datasets 

t_stat_df <- bind_rows(
  tidytable(method = "zero", t = lab_vs_wild_da$t),
  tidytable(method = "randomforest", t = lab_vs_wild_rf_da$t),
  tidytable(method = "minProb", t = lab_vs_wild_mp_da$t)
)

# plot facetted histogram
ggplot(t_stat_df, aes(x = t)) +
  geom_histogram(binwidth = 0.5, fill = "grey70") +
  facet_wrap(~method, ncol = 1, scales = "free") +
  labs(x = "t statistic", y = "Count") +
  theme_bw(base_size = 14)

ggplot(t_stat_df, aes(x = t)) +
  geom_histogram(aes(y = after_stat(density)),binwidth = 1, fill = "grey40") +
  geom_density(alpha = 0.2, fill = "red3") +
  facet_wrap(~method, ncol = 1, scales = "free") +
  labs(x = "t statistic", y = "Density") +
  theme_bw(base_size = 14)


#### Dstl CHL ####

# read in minprob imputed df
dstl_chl_log2_minprob_df <- fread("output/03_imputation/chl_70_minprob_log2.csv")

# Confirm data is in matrix format and numeric
is.matrix(dstl_chl_log2_minprob_df) # False
is.numeric(dstl_chl_log2_minprob_df) # False

# Convert minprob to numeric matrix
dstl_chl_log2_minprob_mat <- data.matrix(dstl_chl_log2_minprob_df[,-1])
rownames(dstl_chl_log2_minprob_mat) <- dstl_chl_log2_minprob_df[[1]]
mode(dstl_chl_log2_minprob_mat) <- "numeric"

# save
saveRDS(dstl_chl_log2_minprob_mat, 
        "proc/04_differential_abundance/dstl_chl_log2_minprob_mat.rds")

## Mean-SD plots of log2 dLFQ intensities ####
# Check order of samples by column in each matrix matches metadata - should return TRUE
identical(colnames(dstl_chl_log2_minprob_mat), meta_dstl_chl$sample_id)


## Differential abundance analysis - Limma ####

# Define contrast we are interested in (lab v wild)
condition <- factor(meta_dstl_chl$group, levels = c("Wildtype", "Lab"))
design <- model.matrix(~condition)


fit <- lmFit(dstl_chl_log2_minprob_mat, design)
fit <- eBayes(fit)

results_mp_chl <- topTable(fit, coef = "conditionLab", number = Inf)
lab_vs_wild_mp_da_chl <- results_mp_chl |>
  as_tidytable(.keep_rownames = "prot_id") |>
  mutate(pval_under_05 = if_else(adj.P.Val < 0.05, TRUE, FALSE)) |>
  arrange(adj.P.Val)

volcano(lab_vs_wild_mp_da_chl)

# save
saveRDS(lab_vs_wild_mp_da_chl, "proc/04_differential_abundance/lab_vs_wild_mp_da_chl.rds")

write.csv(lab_vs_wild_mp_da, 
          "output/04_differential_abundance/lab_vs_wild_mp_da_stats.csv")
write.csv(lab_vs_wild_mp_da_chl, 
          "output/04_differential_abundance/lab_vs_wild_mp_da_chl_stats.csv")

# Save environment 
save.image("output/04_differential_abundance/environment.RData")








