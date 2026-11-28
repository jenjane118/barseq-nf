#!/usr/bin/env python3
"""Combine per-sample barcount tables into one table: one row per gene, one column per sample."""
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--samples", nargs="+", required=True)
ap.add_argument("--files", nargs="+", required=True)
args = ap.parse_args()

# Nextflow passes the files in the same order as the sample names
tables = []
for sample, path in sorted(zip(args.samples, args.files)):
    df = pd.read_csv(path, index_col=0)
    df = df[df.index != "unassigned"]
    tables.append(df["count_postFilters"].rename(sample))
    genes = df["gene"]

wide = pd.concat(tables, axis=1).fillna(0).astype(int)
wide.insert(0, "gene", genes.reindex(wide.index))
wide.index.name = "barcode"
wide = wide.sort_values("gene")
wide.to_csv(args.out)
print(f"Wrote {args.out}: {wide.shape[0]} barcodes x {len(tables)} samples")
