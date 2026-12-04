# Workflow to add Uniprot Y pestis var. orientalis GO and KEGG terms to the BVBRC IDs 
# used in the analysis 
# script should be run interactively
# working directory is "/ypestis_lab_v_wild_identification"

cd /path/to/ypestis_lab_v_wild_identification

# 01: Filter FASTA file containing all anthracis sequences in analysis by anthracis_IDs produced in R
# script 02_

seqkit grep -f ./R/output/02_exploratory_data_analysis/2025-10-02dstl_unique_bvbrc_IDs.txt \
	databases/ypestis/ypestis_co92_214092.FASTA \
	-o databases/ypestis/y_pestis_bvbrc_dlfq_unique_proteins.fasta

	
# confirm all sequences were successfully extracted 

seqkit stats databases/ypestis/y_pestis_bvbrc_dlfq_unique_proteins.fasta
wc -l ./R/output/02_exploratory_data_analysis/2025-10-02dstl_unique_bvbrc_IDs.txt

# both returned 1769 - all sequences successfully extracted


# make blast database using ypestis ref downloaded from uniprot (02/10/2025)
# (https://www.uniprot.org/proteomes/UP000000815)

makeblastdb -in databases/ypestis/uniprotkb_proteome_UP000000815_2025_10_02.fasta \
-dbtype prot -out databases/blast/uniprot_ypestis_orientalis

# blast unique bvbrc dlfq seqs against the uniprot blast db
blastp -query databases/ypestis/y_pestis_bvbrc_dlfq_unique_proteins.fasta -db databases/blast/uniprot_ypestis_orientalis \
	-outfmt "6 qseqid sseqid pident length qlen evalue bitscore qcovs" \
	-max_target_seqs 1 -evalue 1e-10 \
	-qcov_hsp_perc 90 \
	-out databases/blast/bvbrc_to_uniprot_yp_blast_result.tsv


# Run API search to pull associated Go and KEGG terms from uniprot 
# (can take a while to run)
python python/code/01_fetch_uniprot_annotations.py

# Now ready to perform GO analysis
