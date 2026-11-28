#!/usr/bin/env python3
"""Tidy a barcode table for barcount.py.

barcount.py expects exactly two comma-separated columns (gene,barcode) and no
header. Tables saved from Excel often have a header row, a hidden byte-order
mark and Windows line endings, so this removes them and checks for duplicates.
"""
import re
import sys

src, dst = sys.argv[1], sys.argv[2]
rows, seen, problems = [], {}, []

with open(src, encoding="utf-8-sig", newline="") as fh:
    for n, line in enumerate(fh, start=1):
        line = line.strip().replace("\r", "")
        if not line:
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) != 2:
            problems.append(f"line {n}: expected 2 columns (gene,barcode), found {len(parts)}")
            continue
        gene, barcode = parts
        barcode = barcode.upper()
        if not re.fullmatch(r"[ACGTN]+", barcode):
            if n == 1:          # header row, e.g. "Genes,UpTag barcodes"
                continue
            problems.append(f"line {n}: '{barcode}' is not a DNA sequence")
            continue
        if barcode in seen:
            problems.append(f"line {n}: barcode {barcode} is also on line {seen[barcode]}")
            continue
        seen[barcode] = n
        rows.append(f"{gene},{barcode}\n")

if problems:
    sys.exit("Problems in barcode table " + src + ":\n  " + "\n  ".join(problems[:20]))

with open(dst, "w") as out:
    out.writelines(rows)
print(f"{len(rows)} barcodes read from {src}")
