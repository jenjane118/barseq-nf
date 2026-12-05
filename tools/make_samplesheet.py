#!/usr/bin/env python3
"""
Make a samplesheet for barseq-nf from a folder of FASTQ files.

Examples
--------
All samples in the folder are UpTags:
    python3 ~/pipelines/barseq-nf/tools/make_samplesheet.py --fastq_dir /path/to/fastq --tag up

Some samples are UpTags and some DownTags (one sample name per line in each list):
    python3 ~/pipelines/barseq-nf/tools/make_samplesheet.py --fastq_dir /path/to/fastq \
        --uptag_list uptag_samples.txt --downtag_list downtag_samples.txt

To add the optional dna_sample column (which UpTag and DownTag samples come
from the same DNA sample, used by the UpTag/DownTag checks), also give a CSV with
two columns, sample and dna_sample:
    python3 make_samplesheet.py ... --dna_samples dna_samples.csv

It finds pairs of files named like  STI9415A1_S63_L003_R1_001.fastq.gz / ..._R2_001.fastq.gz
and calls the sample "STI9415A1_S63" (the part before _L00x).
Open the result in Excel to check it before running the pipeline.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

ap = argparse.ArgumentParser(description="Make a barseq-nf samplesheet from a folder of FASTQ files.")
ap.add_argument("--fastq_dir", required=True, help="folder containing the R1/R2 .fastq.gz files")
ap.add_argument("--tag", choices=["up", "down"], help="use this tag for every sample")
ap.add_argument("--uptag_list", help="text file of UpTag sample names, one per line")
ap.add_argument("--downtag_list", help="text file of DownTag sample names, one per line")
ap.add_argument("--dna_samples", help="optional CSV with columns sample,dna_sample (pairs UpTag and DownTag samples)")
ap.add_argument("--out", default="samplesheet.csv", help="output file (default: samplesheet.csv)")
args = ap.parse_args()

if not args.tag and not (args.uptag_list or args.downtag_list):
    sys.exit("Please give either --tag up/down, or --uptag_list and/or --downtag_list")


def read_list(path):
    if not path:
        return set()
    return {line.strip() for line in open(path, encoding="utf-8-sig") if line.strip()}


up, down = read_list(args.uptag_list), read_list(args.downtag_list)
both = up & down
if both:
    sys.exit(f"These samples are in both the UpTag and DownTag lists: {', '.join(sorted(both))}")

fastq_dir = Path(args.fastq_dir).expanduser().resolve()
r1_files = sorted(fastq_dir.glob("*_R1*.f*q.gz"))
if not r1_files:
    sys.exit(f"No *_R1*.fastq.gz files found in {fastq_dir}")


def natural(name):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


rows, skipped = [], []
for r1 in r1_files:
    r2 = r1.with_name(r1.name.replace("_R1", "_R2", 1))
    if not r2.exists():
        skipped.append(f"{r1.name} (no matching R2 file)")
        continue
    sample = re.split(r"_L\d{3}_R1|_R1", r1.name)[0]
    if args.tag:
        tag = args.tag
    elif sample in up:
        tag = "up"
    elif sample in down:
        tag = "down"
    else:
        skipped.append(f"{sample} (not in either list)")
        continue
    rows.append({"sample": sample, "fastq_1": str(r1), "fastq_2": str(r2), "tag": tag})

missing = (up | down) - {r["sample"] for r in rows}
rows.sort(key=lambda r: (r["tag"] != "up", natural(r["sample"])))

fields = ["sample", "fastq_1", "fastq_2", "tag"]
if args.dna_samples:
    with open(args.dna_samples, encoding="utf-8-sig", newline="") as fh:
        dna = {}
        for rec in csv.DictReader(fh):
            rec = {k.strip().lower(): (v or "").strip() for k, v in rec.items() if k}
            if rec.get("sample"):
                dna[rec["sample"]] = rec.get("dna_sample", "")
    fields.append("dna_sample")
    for r in rows:
        r["dna_sample"] = dna.get(r["sample"], "")
    unpaired = [r["sample"] for r in rows if not r["dna_sample"]]
    if unpaired:
        print(f"  note: no dna_sample given for {len(unpaired)} sample(s): {', '.join(unpaired[:6])}"
              f"{' ...' if len(unpaired) > 6 else ''}")

with open(args.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print(f"Wrote {args.out} with {len(rows)} samples "
      f"({sum(r['tag'] == 'up' for r in rows)} UpTag, {sum(r['tag'] == 'down' for r in rows)} DownTag)")
for s in skipped:
    print(f"  skipped: {s}")
for s in sorted(missing, key=natural):
    print(f"  WARNING: {s} is in your list but no FASTQ files were found for it")
