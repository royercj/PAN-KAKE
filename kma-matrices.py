#!/usr/bin/env python3
"""
Generate presence-absence matrices from KMA results files and a pangenome reference.

Usage:
    python kma-matrices.py --results-dir <dir> --pangenome <pangenome.txt> [--outdir <dir>] [--prefix <prefix>]

Outputs three TSV files:
    <prefix>presence_absence_CORE.tsv
    <prefix>presence_absence_NONCORE.tsv
    <prefix>presence_absence_RARE.tsv

Each matrix has samples as rows and gene families as columns (1 = present, 0 = absent).
"""

import argparse
import glob
import os
import re
import sys

import pandas as pd


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description="Build presence-absence matrices from KMA results and a pangenome file."
    )
    parser.add_argument(
        "--results-dir", required=True,
        help="Directory containing result files named SAMPLE.995.KMA-MERGED-qid<float>.tsv"
    )
    parser.add_argument(
        "--pangenome", required=True,
        help="Path to pangenome.txt (tab-separated, must contain 'consensus_gene_name' and 'type' columns)"
    )
    parser.add_argument(
        "--outdir", default=".",
        help="Directory to write output matrices (default: current directory)"
    )
    parser.add_argument(
        "--prefix", default="",
        help="Optional prefix for output filenames (e.g. 'myproject_' -> myproject_presence_absence_CORE.tsv)"
    )
    return parser.parse_args()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

RESULT_PATTERN = re.compile(
    r"^(?P<sample>.+?)\.995\.KMA-MERGED-qid[\d.]+\.tsv$",
    re.IGNORECASE,
)

VALID_TYPES = {"CORE", "NONCORE", "RARE"}


def extract_sample_name(filename: str) -> str | None:
    """Return the SAMPLE portion of a result filename, or None if it doesn't match."""
    m = RESULT_PATTERN.match(os.path.basename(filename))
    return m.group("sample") if m else None


def load_pangenome(path: str) -> dict[str, set[str]]:
    """
    Load pangenome.txt and return a dict mapping each type ('CORE', 'NONCORE', 'RARE')
    to the set of group IDs (e.g. g0001, g00023.2) that belong to it.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = df.columns.str.strip()

    required = {"group", "type"}
    missing = required - set(df.columns)
    if missing:
        sys.exit(f"ERROR: pangenome file is missing columns: {missing}")

    df["type"] = df["type"].str.strip().str.upper()
    df["group"] = df["group"].str.strip()

    unknown = set(df["type"].dropna()) - VALID_TYPES
    if unknown:
        print(f"WARNING: pangenome contains unexpected type values (ignored): {unknown}")

    families_by_type: dict[str, set[str]] = {t: set() for t in VALID_TYPES}
    for _, row in df.iterrows():
        t = row["type"]
        group = row["group"]
        if t in VALID_TYPES and pd.notna(group) and group != "":
            families_by_type[t].add(group)

    return families_by_type


def load_result_file(path: str) -> set[str]:
    """
    Load a single result TSV and return the set of group IDs present in it.
    """
    try:
        df = pd.read_csv(path, sep="\t", dtype=str)
    except Exception as e:
        print(f"WARNING: could not read {path}: {e}")
        return set()

    df.columns = df.columns.str.strip()

    if "group" not in df.columns:
        print(f"WARNING: 'group' column not found in {path} - skipping")
        return set()

    return set(df["group"].dropna().str.strip())


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # --- Load pangenome reference ------------------------------------------
    print(f"Loading pangenome: {args.pangenome}")
    families_by_type = load_pangenome(args.pangenome)
    for t, genes in families_by_type.items():
        print(f"  {t}: {len(genes)} gene families")

    # --- Discover result files ---------------------------------------------
    pattern = os.path.join(args.results_dir, "*.tsv")
    all_tsv = sorted(glob.glob(pattern))
    result_files = [(extract_sample_name(f), f) for f in all_tsv]
    result_files = [(s, f) for s, f in result_files if s is not None]

    if not result_files:
        sys.exit(
            f"ERROR: no result files matching SAMPLE.995.KMA-MERGED-qid<float>.tsv "
            f"found in {args.results_dir}"
        )

    print(f"\nFound {len(result_files)} result file(s).")

    # --- Build presence sets per sample ------------------------------------
    sample_genes: dict[str, set[str]] = {}
    for sample, path in result_files:
        print(f"  Reading {os.path.basename(path)} - sample '{sample}'")
        sample_genes[sample] = load_result_file(path)

    samples = sorted(sample_genes.keys())

    # --- Build and write one matrix per type --------------------------------
    for gene_type in VALID_TYPES:
        families = sorted(families_by_type[gene_type])
        if not families:
            print(f"\nNo gene families found for type '{gene_type}' - skipping.")
            continue

        rows = []
        for sample in samples:
            present = sample_genes[sample]
            row = {gene: (1 if gene in present else 0) for gene in families}
            row["sample"] = sample
            rows.append(row)

        matrix = pd.DataFrame(rows).set_index("sample")[families]

        out_path = os.path.join(args.outdir, f"{args.prefix}presence_absence_{gene_type}.tsv")
        matrix.to_csv(out_path, sep="\t")
        print(
            f"\n{gene_type} matrix: {matrix.shape[0]} samples x {matrix.shape[1]} gene families"
            f"\n  Written to: {out_path}"
        )

        # Quick summary
        total_possible = matrix.shape[0] * matrix.shape[1]
        total_present = int(matrix.values.sum())
        pct = 100 * total_present / total_possible if total_possible else 0
        print(f"  Fill rate: {total_present}/{total_possible} ({pct:.1f}% present)")

    print("\nDone.")


if __name__ == "__main__":
    main()