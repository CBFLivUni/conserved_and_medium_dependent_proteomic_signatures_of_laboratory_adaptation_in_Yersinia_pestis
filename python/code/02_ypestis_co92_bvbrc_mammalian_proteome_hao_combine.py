# This script takes the Y. pestis CO92 FASTA file and combines it
# with the full proteome databases from cattle and pig, plus
# the Hao contaminants file.
# FASTA headers from the CO92 FASTA are also restructured to match Uniprot's,
# for compatibility with MaxQuant

import os
import re
from Bio import SeqIO

# Directory containing the FASTA files
input_folder = "databases/ypestis_plus_mammals"

# Output FASTA file
output_file = "databases/combined/y_pestis_co92_bvbrc_hao_cattle_pig.fasta"


# Function to homogenise headers, ignores Uniprot FASTA identifiers and updates BV-BRC's
def homogenise_header(record):
    if not re.match(r"[^|]*\|(.*?)\|", record.id):
        parts = record.description.split(" ")
        record.id = f"{parts[0]}|{parts[0]}".replace("|fig", "")
        # Remove ID from description to avoid redundancy after seqIO.write
        record.description = " ".join(parts[1:])
    return record


# Get a list of all FASTA files in the directory
input_files = [
    os.path.join(input_folder, f)
    for f in os.listdir(input_folder)
    if f.endswith((".fasta", ".FASTA"))
]

# Open the output file for writing
with open(output_file, "w") as outfile:
    for file in input_files:
        # Parse each input file and write to the output file with homogenized headers
        for record in SeqIO.parse(file, "fasta"):
            homogenised_record = homogenise_header(record)
            SeqIO.write(homogenised_record, outfile, "fasta")

print(f"Combined FASTA file created: {output_file}")
