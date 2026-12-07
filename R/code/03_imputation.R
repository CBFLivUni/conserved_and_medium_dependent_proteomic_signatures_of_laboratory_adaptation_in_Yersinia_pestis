# Set up

# Code adapted from Anthony Evan's cholangiocarcinoma slices repo
# https://github.com/CBFLivUni/LRandle_cholangiocarcinoma_slices/blob/master/code/02_imputation.R

# clear environment
rm(list = ls())

### Load packages ####
library(tidytable) # Fast data wrangling
library(ggplot2) # For plotting
library(cowplot) # Plot theme
library(imp4p) # Missing value imputation: RF, MLE, SLSA
library(rrcovNA) # ImpSeq & ImpSeq-prob
library(imputeLCMD) # MinProb
library(multiUS) # Seq-KNN
library(pheatmap) # Heatmaps
library(RColorBrewer) # For plot colours
library(stringr)
library(ggdist)
library(missForest)

### Plot themes ####
theme_set(theme_cowplot(font_size = 16))

# Colourblind-safe colour palettes
# Okabe-Ito 9 colours
col_palette <- as.vector(palette.colors())

# 15 colours
col_palette_15 <- c("#000000","#004949","#009292","#ff6db6","#ffb6db",
                    "#490092","#006ddb","#b66dff","#6db6ff","#b6dbff",
                    "#920000","#924900","#db6d00","#24ff24","#ffff6d")

# Import useful functions and dataframes
source("code/00_functions.R")

# Create output folders (R/output and most of R/proc are not tracked by git)
for (d in c("output/03_imputation",
            "proc/03_imputation")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
source("code/00_imput_funcs.R") # Emily Johnson's functions
load("output/02_exploratory_data_analysis/environment.RData")

# NAguideR ranked impseq, impseqrob, rf and seqknn as best performing imputation methods for this data 
# This covers both global and local methods,
# also include a left-censored approach for comparison - try minprob 

# We will also compare log2(x + 1) to cLOESS(log2(x + 1)) normalisation

# ## Data imputation ####
# Check that assay data samples are ordered to match the sample data,
# should return TRUE
identical(colnames(dstl_bhi_mq_dlfq_NA_log2), meta$sample_id)
identical(colnames(dstl_bhi_mq_dlfq_NA_log2_cloess), meta$sample_id)

# Set seed to enable replication 
set.seed(123)

### Global similarity methods ####

#### ImpSeq ####
dstl_bhi_log2_impSeq <- as.data.frame(impSeq(dstl_bhi_mq_dlfq_NA_log2))
dstl_bhi_log2_cloess_impSeq <- as.data.frame(impSeq(dstl_bhi_mq_dlfq_NA_log2_cloess))

# Export
fwrite(dstl_bhi_log2_impSeq, "output/03_imputation/bhi_70_imp_seq_log2.csv",
       row.names = TRUE)

fwrite(dstl_bhi_log2_cloess_impSeq, "output/03_imputation/bhi_70_imp_seq_cloess.csv",
       row.names = TRUE)

# ImpSeq-rob (robust sequential imputation of missing values)
dstl_bhi_log2_impSeq_prob <- impSeqRob(dstl_bhi_mq_dlfq_NA_log2, alpha = 0.9)
dstl_bhi_log2_impSeq_prob <- dstl_bhi_log2_impSeq_prob$x
dstl_bhi_log2_impSeq_prob <- as.data.frame(dstl_bhi_log2_impSeq_prob)

dstl_bhi_log2_cloess_impSeq_prob <- impSeqRob(dstl_bhi_mq_dlfq_NA_log2_cloess, alpha = 0.9)
dstl_bhi_log2_cloess_impSeq_prob <- dstl_bhi_log2_cloess_impSeq_prob$x
dstl_bhi_log2_cloess_impSeq_prob <- as.data.frame(dstl_bhi_log2_cloess_impSeq_prob)


# Export
fwrite(dstl_bhi_log2_impSeq_prob, "output/03_imputation/bhi_70_imp_seq_rob_log2.csv",
       row.names = TRUE)

fwrite(dstl_bhi_log2_cloess_impSeq_prob, "output/03_imputation/bhi_70_imp_seq_rob_log2_cloess.csv",
       row.names = TRUE)


### Local similarity methods ####
#### Random forest ####

# # Using no sample information
# Note that missForest requires columns as variables and rows as observations
dstl_bhi_log2_rf <- missForest(as.data.frame(t(dstl_bhi_mq_dlfq_NA_log2)))
dstl_bhi_log2_rf_df <- as.data.frame(t(dstl_bhi_log2_rf$ximp))

dstl_bhi_log2_cloess_rf <- missForest(as.data.frame(t(dstl_bhi_mq_dlfq_NA_log2_cloess)))
dstl_bhi_log2_cloess_rf_df <- as.data.frame(t(dstl_bhi_log2_cloess_rf$ximp))

# Export
fwrite(dstl_bhi_log2_rf_df, "output/03_imputation/bhi_70_random_forest_log2.csv",
       row.names = TRUE)

fwrite(dstl_bhi_log2_cloess_rf_df, "output/03_imputation/bhi_70_random_forest_log2_cloess.csv",
       row.names = TRUE)


#### Seq-KNN ####
dstl_bhi_log2_seqKNN <- as.data.frame(seqKNNimp(dstl_bhi_mq_dlfq_NA_log2, k = 9))      
dstl_bhi_log2_cloess_seqKNN <- as.data.frame(seqKNNimp(dstl_bhi_mq_dlfq_NA_log2_cloess, k = 9))

# Export
fwrite(dstl_bhi_log2_seqKNN, "output/03_imputation/bhi_70_seq_knn_log2.csv",
       row.names = TRUE)

fwrite(dstl_bhi_log2_cloess_seqKNN, "output/03_imputation/bhi_70_seq_knn_log2_cloess.csv")

### Left censored/single value method ####

#### MinProb ####
dstl_bhi_log2_minprob <- as.data.frame(imputeLCMD::impute.MinProb(dstl_bhi_mq_dlfq_NA_log2,
                                                                  q = 0.01,
                                                                  tune.sigma = 1))

dstl_bhi_log2_cloess_minprob <- as.data.frame(imputeLCMD::impute.MinProb(dstl_bhi_mq_dlfq_NA_log2_cloess,
                                                                         q = 0.01,
                                                                         tune.sigma = 1))

# Export
fwrite(dstl_bhi_log2_minprob, "output/03_imputation/bhi_70_minprob_log2.csv",
       row.names = TRUE)

fwrite(dstl_bhi_log2_cloess_minprob, "output/03_imputation/bhi_70_minprob_log2_cloess.csv",
       row.names = TRUE)


#### Following exploration in markdown/imputation_exploration.qmd, we will further explore
#### imputation of log2-normalised values imputed with random forest, 
#### zero imputed values, and MinProb  

# Impute Dstl CHL with RF and MinProb ####

# replace all zeros in matrix with NA 
dstl_chl_mq_dlfq_log2_NA <- dstl_chl_mq_dlfq_log2
dstl_chl_mq_dlfq_log2_NA[dstl_chl_mq_dlfq_log2_NA == 0] <- NA

# export 
fwrite(dstl_chl_mq_dlfq_log2_NA, "proc/03_imputation/dstl_chl_log2_NA.csv",
       row.names = TRUE)

# Check that assay data samples are ordered to match the sample data 
identical(colnames(dstl_chl_mq_dlfq_log2_NA), meta_dstl_chl$sample_id)

# Random forest without sample info
# Note that missForest requires columns as variables and rows as observations
dstl_chl_log2_rf <- missForest(as.data.frame(t(dstl_chl_mq_dlfq_log2_NA)))
dstl_chl_log2_rf_df <- as.data.frame(t(dstl_chl_log2_rf$ximp))

# Export
fwrite(dstl_chl_log2_rf_df, "output/03_imputation/chl_70_random_forest_log2.csv",
       row.names = TRUE)


#### Left censored imputation with MinProb ####
dstl_chl_log2_minprob <- as.data.frame(imputeLCMD::impute.MinProb(dstl_chl_mq_dlfq_log2_NA,
                                                                  q = 0.01,
                                                                  tune.sigma = 1))

# Export
fwrite(dstl_chl_log2_minprob, "output/03_imputation/chl_70_minprob_log2.csv",
       row.names = TRUE)



## PXD002955 ####

# replace all zeros in matrix with NA
brc_PXD002955_mq_dlfq_log2_NA <- brc_PXD002955_mq_dlfq_log2 
brc_PXD002955_mq_dlfq_log2_NA[brc_PXD002955_mq_dlfq_log2_NA == 0] <- NA

# export
fwrite(brc_PXD002955_mq_dlfq_log2_NA, "proc/03_imputation/PXD002955_log2_NA.csv",
       row.names = TRUE)

# Check that assay data samples are ordered to match the sample data,
# should return TRUE
identical(colnames(brc_PXD002955_mq_dlfq_log2_NA), meta_PXD002955$sample_id)


#### Left censored imputation with MinProb ####
PXD002955_log2_minprob <- as.data.frame(imputeLCMD::impute.MinProb(brc_PXD002955_mq_dlfq_log2_NA,
                                                                   q = 0.01,
                                                                   tune.sigma = 1))


# Export
fwrite(PXD002955_log2_minprob, "output/03_imputation/pxd002955_70_minprob_log2.csv",
       row.names = TRUE)

## PXD002961 ####

# replace all zeros in matrix with NA
brc_PXD002961_mq_dlfq_log2_NA <- brc_PXD002961_mq_dlfq_log2
brc_PXD002961_mq_dlfq_log2_NA[brc_PXD002961_mq_dlfq_log2_NA == 0] <- NA

# export 
fwrite(brc_PXD002961_mq_dlfq_log2_NA, "proc/03_imputation/PXD002961_log2_NA.csv",
       row.names = TRUE)

# Check that assay data samples are ordered to match the sample data,
# should return TRUE
identical(colnames(brc_PXD002961_mq_dlfq_log2_NA), meta_PXD002961$sample_id)

#### Left censored imputation with MinProb ####
PXD002961_log2_minprob <- as.data.frame(imputeLCMD::impute.MinProb(brc_PXD002961_mq_dlfq_log2_NA,
                                                                   q = 0.01,
                                                                   tune.sigma = 1))


# Export
fwrite(PXD002961_log2_minprob, "output/03_imputation/pxd002961_70_minprob_log2.csv",
       row.names = TRUE)




## Save environment ####
save.image("output/03_imputation/environment.RData")


