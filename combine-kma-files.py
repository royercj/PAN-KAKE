#!/usr/bin/env python3
"""
Merge and clean KMA TSV results files.

Usage:
    python combine-kma-files.py <input_dir> [--prefix OUTPUT_PREFIX]

Each TSV file should be named: SPECIES-<restoffilename>.tsv
The 'File' column values are cleaned from SAMPLE.995.KMA-MERGED-qid<float> -> SAMPLE
A 'species' column is added based on the filename.
All files are merged into: <prefix>.tsv (default: KMA.995.MERGED-SPECIES)
"""

import argparse
import os
import re
import sys
import pandas as pd


def extract_species(filename: str) -> str:
    """Extract species name: the word before the first '-' in the filename."""
    basename = os.path.basename(filename)
    # Remove .tsv extension, then take everything before the first '-'
    name = os.path.splitext(basename)[0]
    species = name.split("-")[0]
    return species


def clean_sample_name(raw_name: str) -> str:
    """
    Clean sample name from SAMPLE.995.KMA-MERGED-qid<float> to SAMPLE.
    Strips everything from '.995' onward (or any similar suffix pattern).
    """
    # Match and strip: .<digits>.<anything> or .KMA-MERGED-qid<float> suffixes
    cleaned = re.sub(r"\.\d+\..*$", "", str(raw_name))
    return cleaned


def find_tsv_files(directory: str) -> list[str]:
    """Return all .tsv files in the given directory (non-recursive)."""
    if not os.path.isdir(directory):
        print(f"ERROR: '{directory}' is not a valid directory.", file=sys.stderr)
        sys.exit(1)

    tsv_files = sorted(
        os.path.join(directory, f)
        for f in os.listdir(directory)
        if f.lower().endswith(".tsv")
    )
    return tsv_files


def merge_tsv_files(tsv_files: list[str]) -> pd.DataFrame:
    """Read, annotate, and concatenate all TSV files."""
    frames = []

    for filepath in tsv_files:
        try:
            df = pd.read_csv(filepath, sep="\t")
        except Exception as e:
            print(f"WARNING: Could not read '{filepath}': {e}", file=sys.stderr)
            continue

        if "File" not in df.columns:
            print(
                f"WARNING: 'File' column not found in '{filepath}', skipping.",
                file=sys.stderr,
            )
            continue

        # Clean sample names
        df["File"] = df["File"].apply(clean_sample_name)

        # Add species column from filename (insert as second column for readability)
        species = extract_species(filepath)
        df.insert(1, "species", species)

        frames.append(df)
        print(f"  Loaded: {os.path.basename(filepath)}  (species={species}, rows={len(df)})")

    if not frames:
        print("ERROR: No valid TSV files were loaded.", file=sys.stderr)
        sys.exit(1)

    merged = pd.concat(frames, ignore_index=True)
    return merged


def main():
    parser = argparse.ArgumentParser(
        description="Merge KMA TSV results files with sample-name cleaning and species annotation."
    )
    parser.add_argument(
        "input_dir",
        help="Directory containing the TSV files to merge.",
    )
    parser.add_argument(
        "--prefix",
        default="KMA.995.MERGED-SPECIES",
        help="Output file prefix (default: KMA.995.MERGED-SPECIES). "
             "The output will be saved as <prefix>.tsv in the input directory.",
    )
    args = parser.parse_args()

    input_dir = os.path.abspath(args.input_dir)
    output_path = os.path.join(input_dir, f"{args.prefix}.tsv")

    print(f"\nScanning: {input_dir}")
    tsv_files = find_tsv_files(input_dir)

    if not tsv_files:
        print("ERROR: No .tsv files found in the directory.", file=sys.stderr)
        sys.exit(1)

    print(f"Found {len(tsv_files)} TSV file(s):\n")
    merged_df = merge_tsv_files(tsv_files)

    merged_df.to_csv(output_path, sep="\t", index=False)

    print(f"\nDone! Merged {len(tsv_files)} file(s) ? {output_path}")
    print(f"Total rows: {len(merged_df)}  |  Columns: {len(merged_df.columns)}")
    print(f"Species found: {', '.join(sorted(merged_df['species'].unique()))}")


if __name__ == "__main__":
    main()