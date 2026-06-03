#!/usr/bin/env python3
import csv

def find_missing_families(data_file, gene_family_file, output_file):
    # Collect all unique group IDs from the data file
    data_groups = set()
    with open(data_file, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            data_groups.add(row['group'].strip())

    print(f"Groups found in data file: {sorted(data_groups)}")

    # Read gene family file and write missing families to output
    missing_count = 0
    with open(gene_family_file, newline='') as f_in, \
         open(output_file, 'w', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        # Strip whitespace from field names (handles trailing spaces/tabs)
        reader.fieldnames = [h.strip() for h in reader.fieldnames]

        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            group = row['group'].strip()
            if group not in data_groups:
                # Clean up any whitespace in values
                writer.writerow({k: v.strip() for k, v in row.items()})
                missing_count += 1

    print(f"Missing families written to '{output_file}': {missing_count} entries")


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 4:
        data_file      = sys.argv[1]
        gene_fam_file  = sys.argv[2]
        output_file    = sys.argv[3]
    else:
        # Default filenames — edit these if running without arguments
        data_file      = "data.tsv"
        gene_fam_file  = "gene_families.tsv"
        output_file    = "missing-families.tsv"

    find_missing_families(data_file, gene_fam_file, output_file)