#!/usr/bin/env python3
"""
Compare the pipeline's counts with an earlier analysis (one barcount .csv per sample).

usage:
    python3 ~/pipelines/barseq-nf/tools/compare_with_old.py --old_dir /path/to/data/fastq/barcount_out --results results

This compares every sample in the pipeline's results (UpTag and DownTag) with
the earlier analysis. To compare just one table, use --new instead of --results:
    python3 ~/pipelines/barseq-nf/tools/compare_with_old.py --old_dir /path/to/barcount_out --new results/counts_uptag.csv

The old folder should hold the per-sample barcount tables, named <sample>.csv
(as the Snakemake workflow wrote them). Only plain Python is needed (no pandas).
"""
import argparse
import csv
import math
import os
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--old_dir", required=True, help="folder with the earlier <sample>.csv barcount tables")
ap.add_argument("--results", help="the pipeline's results folder (compares UpTag and DownTag samples)")
ap.add_argument("--new", help="or: one table, counts_uptag.csv or counts_downtag.csv")
ap.add_argument("--out", default="comparison_with_old.csv")
args = ap.parse_args()


def read_old(path):
    counts = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            bc = row[""] if "" in row else next(iter(row.values()))
            if bc in ("unassigned",) or not row.get("count_postFilters"):
                continue
            try:
                counts[bc] = int(float(row["count_postFilters"]))
            except ValueError:
                continue
    return counts


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")


if args.results:
    tables = [os.path.join(args.results, f"counts_{t}tag.csv") for t in ("up", "down")]
    tables = [t for t in tables if os.path.exists(t)]
    if not tables:
        sys.exit(f"No counts_uptag.csv or counts_downtag.csv found in {args.results}")
elif args.new:
    tables = [args.new]
else:
    sys.exit("Please give --results (the pipeline's results folder) or --new (one counts table)")

samples, new, tag_of = [], {}, {}
for table in tables:
    tag = "downtag" if "downtag" in os.path.basename(table) else "uptag"
    with open(table, newline="") as fh:
        reader = csv.DictReader(fh)
        these = [c for c in reader.fieldnames if c not in ("barcode", "gene")]
        for s in these:
            new[s], tag_of[s] = {}, tag
        for row in reader:
            for s in these:
                new[s][row["barcode"]] = int(row[s])
    samples += these

rows = []
for s in samples:
    old_path = os.path.join(args.old_dir, f"{s}.csv")
    if not os.path.exists(old_path):
        rows.append({"sample": s, "tag": tag_of[s], "result": f"no old file found ({s}.csv)"})
        continue
    old = read_old(old_path)
    barcodes = sorted(set(new[s]) & set(old))
    o = [old[b] for b in barcodes]
    n = [new[s][b] for b in barcodes]
    differ = sum(a != b for a, b in zip(o, n))
    rows.append({
        "sample": s, "tag": tag_of[s],
        "result": "IDENTICAL" if differ == 0 else "different",
        "total_old": sum(o), "total_new": sum(n),
        "barcodes_compared": len(barcodes), "barcodes_with_different_count": differ,
        "largest_difference": max((abs(a - b) for a, b in zip(o, n)), default=0),
        "correlation": round(pearson(o, n), 6) if len(barcodes) > 1 else "",
    })

cols = ["sample", "tag", "result", "total_old", "total_new", "barcodes_compared",
        "barcodes_with_different_count", "largest_difference", "correlation"]
with open(args.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)

ident = sum(r["result"] == "IDENTICAL" for r in rows)
print(f"{ident} of {len(rows)} samples identical to the old analysis (details in {args.out})")
for r in rows:
    if r["result"] != "IDENTICAL":
        print(f"  {r['sample']} ({r['tag']}): {r['result']}"
              + (f" - {r['barcodes_with_different_count']} barcodes differ, largest by {r['largest_difference']},"
                 f" totals {r['total_old']} vs {r['total_new']}, correlation {r['correlation']}"
                 if r.get("total_old") is not None else ""))
sys.exit(0)
