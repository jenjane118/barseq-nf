#!/usr/bin/env python3
"""
Combine the per-sample FASTQ checks, compare samples with each other, and
decide which samples go on to the rest of the pipeline.

FAIL (sample is not processed): corrupt file, no reads, R1/R2 read numbers
     differ, R1/R2 read names differ.
WARN (sample is processed, but have a look): read length differs from most
     other samples, R1 and R2 lengths differ, many fewer reads than the other
     samples, low Q30.
"""
import argparse
import csv
import glob
import re
import statistics
from collections import Counter

ap = argparse.ArgumentParser()
ap.add_argument("--low_reads_fraction", type=float, default=0.1)
ap.add_argument("--min_q30", type=float, default=80)
args = ap.parse_args()

rows = []
for path in sorted(glob.glob("*.fastq_check.tsv")):
    with open(path) as fh:
        rows.extend(csv.DictReader(fh, delimiter="\t"))


def natural(name):
    """sort A1, A2, ... A10 rather than A1, A10, A2"""
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


rows.sort(key=lambda r: (r["tag"] != "up", natural(r["sample"])))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


ok = [r for r in rows if r["status"] == "PASS"]
common_len = Counter(r["r1_max_len"] for r in ok).most_common(1)
common_len = common_len[0][0] if common_len else None
median_reads = statistics.median(num(r["r1_reads"]) for r in ok) if ok else 0

for r in rows:
    warnings = []
    if r["status"] == "PASS":
        if common_len and r["r1_max_len"] != common_len and len(ok) > 2:
            warnings.append(f"read length {r['r1_max_len']} but most samples have {common_len}")
        if r["r1_max_len"] != r["r2_max_len"]:
            warnings.append(f"R1 reads are {r['r1_max_len']} long but R2 reads are {r['r2_max_len']}")
        n = num(r["r1_reads"])
        if len(ok) > 2 and median_reads and n < args.low_reads_fraction * median_reads:
            warnings.append(f"only {int(n):,} reads, the median for this run is {int(median_reads):,}")
        for read in ("r1", "r2"):
            q = num(r[f"{read}_q30"])
            if q is not None and q < args.min_q30:
                warnings.append(f"{read.upper()} has only {q:.0f}% bases >= Q30")
        if warnings:
            r["status"] = "WARN"
            r["problems"] = "; ".join(warnings)

cols = ["sample", "tag", "status", "r1_reads", "r2_reads", "r1_min_len", "r1_avg_len", "r1_max_len",
        "r2_min_len", "r2_avg_len", "r2_max_len", "r1_q30", "r2_q30", "problems"]

with open("fastq_checks.csv", "w", newline="") as out:
    w = csv.DictWriter(out, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

# the same table for the MultiQC report
with open("fastq_checks_mqc.tsv", "w") as out:
    out.write("# id: 'fastq_checks'\n"
              "# section_name: 'FASTQ checks'\n"
              "# description: 'Checks on the raw files before processing. FAIL = sample not processed; "
              "WARN = processed, but have a look.'\n"
              "# plot_type: 'table'\n")
    out.write("\t".join(["Sample"] + cols[1:]) + "\n")
    for r in rows:
        out.write("\t".join([r["sample"]] + [str(r[c] or "") for c in cols[1:]]) + "\n")

failed = [r for r in rows if r["status"] == "FAIL"]
passed = [r["sample"] for r in rows if r["status"] != "FAIL"]
with open("passed_samples.txt", "w") as out:
    out.write("".join(s + "\n" for s in passed))
# the pipeline reads this file and decides whether to stop
with open("failed_samples.txt", "w") as out:
    out.write("".join(f"{r['sample']}: {r['problems']}\n" for r in failed))

for r in rows:
    if r["status"] == "WARN":
        print(f"WARNING  {r['sample']}: {r['problems']}")
for r in failed:
    print(f"FAIL     {r['sample']}: {r['problems']}")
print(f"{len(passed)} of {len(rows)} samples passed the FASTQ checks")

# printed by the pipeline when it is run with --qc_only
with open("samples_to_check.txt", "w") as out:
    for r in rows:
        if r["status"] != "PASS":
            out.write(f"{r['status']}  {r['sample']}: {r['problems']}\n")
