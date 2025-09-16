#!/usr/bin/env python3

import csv
from Bio import SeqIO

#Set up paths to your input and output files
input_tsv = "no_domain_ipscan.tsv"
proteome_fasta_file = "7.cdhit90_filtered_rescued_sequences.fa"
output_filtered_tsv = "PAZ_PIWI_nohmm.tsv"
output_fasta_file = "PAZ_PIWI_nohmm.fa"

#Intepro domain accession numbers for PAZ and PIWI domains
target_domains = {"IPR003100","IPR003165"}

#Filter Interpro output TSV file to pick out the protein sequences that are annotated with a PAZ or PIWI domain
filtered_proteins = set()

with open(input_tsv, 'r') as tsv_file, open(output_filtered_tsv, 'w', newline='') as out_file:
    reader = csv.reader(tsv_file, delimiter='\t')
    writer = csv.writer(out_file, delimiter='\t')
#Look for target domains in row 12 (zero-indexed) - if PAZ or PIWI intepro accession numbers present, write entire row to the output TSV file
    for row in reader:
        interpro_acc = row[11]
        if interpro_acc in target_domains:
            writer.writerow(row)
            filtered_proteins.add(row[0])

#Extract sequences present in output TSV from the proteome fasta file
with open(proteome_fasta_file, 'r') as fasta_file, open(output_fasta_file, 'w') as out_fasta:
    for record in SeqIO.parse(fasta_file, "fasta"):
        if record.id in filtered_proteins:
            SeqIO.write(record, out_fasta, "fasta")

print(f"Filtered TSV written to {output_filtered_tsv}")
print(f"Filtered sequences written to {output_fasta_file}")


