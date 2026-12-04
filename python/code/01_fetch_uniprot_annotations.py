import pandas as pd
import requests
import time
import os

# Input: BLAST results file
input_file = "databases/blast/bvbrc_to_uniprot_yp_blast_result.tsv"
output_file = "python/proc/ypestis_dlfq_bvbrc_to_uniprot_annotations.tsv"

# Load BLAST results
df = pd.read_csv(input_file, sep="\t", header=None, 
                 names=["Query_ID", "UniProt_ID", "Identity", "Align_Len", "Query_Len", "Evalue", "Bit_Score", "Qcovs"])

# Function to clean UniProt IDs
def clean_uniprot_id(uniprot_entry):
    if uniprot_entry == "No_Hit":
        return None  # Ignore No_Hit entries
    if "|" in uniprot_entry:
        return uniprot_entry.split("|")[1]  # Extracts only the UniProt accession
    return uniprot_entry  # If no "|", return as is

# Apply cleaning to UniProt_ID column
df["UniProt_ID"] = df["UniProt_ID"].apply(clean_uniprot_id)

# Remove rows where UniProt_ID is None (i.e., No_Hit entries)
df = df.dropna(subset=["UniProt_ID"])

# Function to fetch UniProt & KEGG Pathway data (NO KEGG Gene Search)
def fetch_uniprot_data(uniprot_id):
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.txt"
    response = requests.get(url)
    if response.status_code != 200:
        return None, None, None, None  # Return empty if error

    data = response.text
    gene_name, accession, go_accessions, kegg_pathways = None, None, [], []

    for line in data.split("\n"):
        if line.startswith("AC   "):
            accession = line.split()[1].replace(";", "")
        if line.startswith("GN   Name="):
            gene_name = line.split("=")[1].split(";")[0]
        if line.startswith("DR   GO;"):
            go_accessions.append(line.split(";")[1].strip())  # Extracts "GO:0008152"
        if line.startswith("DR   KEGG;"):
            kegg_pathways.append(line.split(";")[1].strip())  # Extracts "map00010"

    return gene_name, accession, ", ".join(go_accessions), ", ".join(kegg_pathways)

# **Resume from existing file** (to avoid redoing completed queries)
if os.path.exists(output_file):
    existing_df = pd.read_csv(output_file, sep="\t")
    processed_ids = set(existing_df["UniProt_ID"])
    print(f"Resuming from {len(processed_ids)} completed queries...")
else:
    processed_ids = set()

# Open file in **append mode**
with open(output_file, "a") as f:
    # Write header if file is new
    if not os.path.exists(output_file) or os.stat(output_file).st_size == 0:
        f.write("Query_ID\tUniProt_ID\tIdentity\tAlign_Len\tQuery_Len\tEvalue\tBit_Score\tGene_Name\tAccession\tGO_Accessions\tKEGG_Pathways\n")

    for index, row in df.iterrows():
        uniprot_id = row["UniProt_ID"]

        # Skip if already processed
        if uniprot_id in processed_ids:
            continue

        # Fetch data
        gene_name, accession, go_accessions, kegg_pathways = fetch_uniprot_data(uniprot_id)

        # Append result to file immediately
        f.write(f"{row['Query_ID']}\t{uniprot_id}\t{row['Identity']}\t{row['Align_Len']}\t{row['Query_Len']}\t{row['Evalue']}\t{row['Bit_Score']}\t{gene_name}\t{accession}\t{go_accessions}\t{kegg_pathways}\n")

        # Print progress every 100 queries
        if (index + 1) % 100 == 0:
            print(f"Processed {index + 1}/{len(df)} UniProt IDs...")

        # Pause to avoid API rate limits
        time.sleep(0.5)

print("Finished UniProt search!")
