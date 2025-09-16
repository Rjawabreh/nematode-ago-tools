#!/usr/bin/env python3

from pprint import pprint
from Bio import SeqIO

#Before you run this script, make sure to run your cd-hit command with the '-d 0' flag so it can include the full fasta header in the .fa.clstr file
#Also make sure to nano into your .fa.clstr file and replace the '*' with 'at 100%'

def parse_clstr_file(clstr_file):
    """Parse the .fa.clstr file and return a dictionary of selected sequences per cluster."""
    clusters = {}
    current_cluster = None

    with open(clstr_file, "r") as file:
        for line in file:
            line = line.strip()
            if line.startswith(">Cluster"):
                # Start a new cluster
                current_cluster = line.split()[1]
                clusters[current_cluster] = {}
            else:
                # Parse sequence entry within a cluster
                parts = line.split(", ")
                length_part = parts[0].split("\t")[1]  # Extract "1989aa" or similar
                length = int(length_part.split("aa")[0])  # Extract length as an integer
                header = parts[1].split("...")[0]  # Extract truncated header
                species = "_".join(header.split("_")[:2])  # Extract species name
                
                # Parse identity score
                if "at" in parts[1]:
                    identity = float(parts[1].split("at ")[-1][:-1])  # Extract numeric value for identity
                else:
                    identity = 100.0  # Default for lines with "100%"

                # If species already exists in cluster, check which entry to retain
                if species in clusters[current_cluster]:
                    existing = clusters[current_cluster][species]
                    # Retain the longer sequence
                    if length > existing["length"]:
                        clusters[current_cluster][species] = {"header": header, "length": length, "identity": identity}
                    # If lengths are equal, retain the one with higher identity
                    elif length == existing["length"] and identity > existing["identity"]:
                        clusters[current_cluster][species] = {"header": header, "length": length, "identity": identity}
                else:
                    # Add new species entry to cluster
                    clusters[current_cluster][species] = {"header": header, "length": length, "identity": identity}
    # print(f'This is the number of clusters: {len(clusters)}')
    # pprint(clusters)
    return clusters

def extract_full_headers(clusters, fasta_file):
    """Replace truncated headers in clusters with full headers from the original FASTA file."""
    header_map = {}
    
    # Build a mapping of truncated to full headers
    for record in SeqIO.parse(fasta_file, "fasta"):
        full_header = record.id
        truncated_header = '>' + full_header
        if truncated_header not in header_map:
            header_map[truncated_header] = []
        header_map[truncated_header].append(full_header)
    
    # Update clusters with full headers
    for cluster in clusters.values():
        for species, data in cluster.items():
            truncated_header = data["header"]
            # Use the full header from the map
            if truncated_header in header_map:
                data["header"] = header_map[truncated_header][0]  # Assuming one match
            else:
                raise ValueError(f"Full header for '{truncated_header}' not found in FASTA file.")
    
    # pprint(clusters)
    return clusters


def write_filtered_fasta(clusters, fasta_file, output_file):
    """Write selected sequences from the original FASTA file to a new file."""
    selected_headers = [data["header"] for cluster in clusters.values() for data in cluster.values()]
    
    with open(output_file, "w") as out_fh:
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id.strip() in selected_headers:
                SeqIO.write(record, out_fh, "fasta")
            else:
                print(record.id)

if __name__ == "__main__":
    # Input and output files
    clstr_file = "6.cdhit90_v3_filtered_formatted_allSpecies.fa.clstr"
    fasta_file = "5.v3_filtered_formatted_allSpecies.fa"
    output_file = "7.cdhit90_rescued_v3_allSpecies.fa"
    
    # Parse the cluster file
    clusters = parse_clstr_file(clstr_file)
    
    # Replace truncated headers with full headers
    clusters = extract_full_headers(clusters, fasta_file)
    
    # Write filtered sequences to a new FASTA file
    write_filtered_fasta(clusters, fasta_file, output_file)
    
    print(f"Filtered FASTA written to: {output_file}")

