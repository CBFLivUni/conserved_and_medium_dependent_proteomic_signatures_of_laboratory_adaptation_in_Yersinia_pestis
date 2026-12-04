# Y. pestis serial passage - lab vs wild project
Code for the identification of lab vs wild strains of Y. pestis.

This project aims to identify signatures of culturing Y. pestis in laboratory media vs limited passaging.

## bash
Contains miscellaneous shell scripts:

- `01_directlfq` performs [directLFQ](https://github.com/MannLabs/directlfq) using files produced by MaxQuant during quantification.
- `02_map_bvbrc_to_uniprot_annot.sh` is used to map Y. pestis BVBRC to UniProt protein IDs via local BLAST. Associated GO and KEGG terms are retrieved using the UniProt API. Script should be opened and run interactively.

## databases 

### blast
Contains Y. pestis blast database and output generated in `02_map_bvbrc_to_uniprot_annot.sh`

### combined 
Contains combined Y. pestis, Hao contaminant, pig and bovine reference FASTA files used by MaxQuant during peptide and protein quantification

### contaminants 
Contains the [Hao group contaminant library](https://github.com/HaoGroup-ProtContLib/Protein-Contaminant-Libraries-for-DDA-and-DIA-Proteomics) (`0602_Universal Contaminants.fasta`) included in the final reference database.

### mammals 
Contains proteomes for possible mammalian protein contaminants:

- Pig (Sus scrofa) `UP000008227_9823.fasta`
- Bovine (Bos taurus) `UP000009136_9913.fasta`

### ypestis 
Contains various Y. pestis fasta files. `ypestis_co92_214092.FASTA` was used as reference in the MaxQuant quantfication. 

## python 

### code 

- `01_fetch_uniprot_annotations.py` is called within `02_map_bvbrc_to_uniprot_annot.sh` to map UniProt annotations to BBVBRC IDs for use in functional enrichment analysis downstream. 

- `02_ypestis_co92_bvbrc_mammalian_proteome_hao_combine.py` combines the Y. pestis CO92 BV-BRC proteome with Hao contaminants and pig and bovine proteomes, for use as reference in maxquant. 

### proc
`ypestis_dlfq_bvbrc_to_uniprot_annotations.tsv` contains output from `01_fetch_uniprot_annotations.py` 

## R
Contains R scripts for the biomarker identification analysis and markdown files for presentations and reports. This folder can be run as an RStudio project by opening `R.Rproj`.

### code 

- `00_functions.R` contains miscellenaous functions.
- `00_imput_funcs.R` contains functions specifically for imputation. 
- `01_qc.R` performs quality control on the MaxQuant output using the [MS-DAP package](https://github.com/ftwkoopmans/msdap). The output reports can be found under `/R/output/01_qc/`.
- `02_exploratory_data_analysis.R` performs normalisation, PCA and explores missingness in the 4 datasets.
- `03_imputation.R` explores methods of imputation in Dstl_BHI, then performs MinProb only on the remaining 3 datasets.
- `04_differential_abundance.R` performs differential abundance analysis with limma. Compares DA results from zero, MinProb and RF MVI in BHI dataset. Performs DA on MinProb imputed Dstl CHL only.
- `05_AUROC_biomarker_ID.R` performs biomarker identification. Calculates AUROC of DA proteins in Dstl_BHI and Dstl_CHL separately. Intersects to identify common potential biomarkers. Further intersects perfect pandidates with PNNL proteins acheiving >0.95 AUC.
- `06_functional_enrichment.R`performs fgsea on both Dstl_BHI and Dstl_CHL, using the ranked t statsitic from DA analysis. 
- `07_manuscript_figures.R` includes code to gneerate all figures in the manuscript.
- `07b_supplementary_manuscript_figures.R` includes code to gneerate all figures supplementary to the manuscript.
- `00A_mammal_run.R` performs identical analysis of proteins mapped to Y. pestis + cow + pig. Dropped from manuscript. 


### markdown
Contains quarto markdown files for update presentations to Dstl.

### output 
- `01_qc` contains `MS-DAP` QC output files.
- `04_differential_abundance` contains environment file for loading into subsequent scripts and markdown files.
- `05_auroc_biomarker_id` contains summary table of perfect biomarkers.
- `06_functional_enrichment` contains gene set sizes for GO terms present in either BHI or CHL sets. 
- `07_MS_figures` contains plots generated for manuscript figures.
- `mammal_inv` contains summary stats and protein IDs generated during run including pig and cow proteins in idenitification and quantification steps. 

### proc
Contains metadata files produced in 01_qc.R

### raw
Contains annotations for GO and pathway from both BV-BRC and UniProt.







