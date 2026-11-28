#!/usr/bin/env python3
"""Make one table of read numbers at each step, for every sample."""
import argparse
import csv
import os
import re

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--fastq_checks", required=True, help="fastq_checks.csv from the QC step (lists every sample)")
ap.add_argument("--min_merge_rate", type=float, default=80)
ap.add_argument("--min_percent_matched", type=float, default=70)
args = ap.parse_args()


def number(text):
    return int(text.replace(",", ""))


rows = []
with open(args.fastq_checks, newline="") as fh:
    for s in csv.DictReader(fh):
        sid = s["sample"]
        r = {"sample": sid, "tag": s["tag"] + "tag"}

        pear = f"{sid}.pear.log"
        if not os.path.exists(pear):
            r["note"] = "not processed: failed the FASTQ checks"
        else:
            m = re.search(r"Assembled reads \.+: ([\d,]+) / ([\d,]+)", open(pear).read())
            if m:
                r["read_pairs"] = number(m.group(2))
                r["merged_reads"] = number(m.group(1))

        dedup = f"{sid}.dedup.log"
        if os.path.exists(dedup):
            m = re.search(r"reads_out (\d+)", open(dedup).read())
            if m:
                r["after_dedup"] = int(m.group(1))

        stats = f"{sid}_stats.csv"
        if os.path.exists(stats):
            for line in open(stats):
                key, _, val = line.strip().partition(",")
                if key and val and key != "":
                    r[key] = val
        rows.append(r)

# friendlier names for barcount's stats
rename = {"fastq_entries": "reads_searched", "failed_findBarcode": "no_barcode_found",
          "unmatched": "barcode_not_in_reference", "sucessfully_matched": "matched_to_gene"}
for r in rows:
    for old, new in rename.items():
        if old in r:
            r[new] = r.pop(old)
    try:
        r["percent_matched"] = round(100 * int(r["matched_to_gene"]) / int(r["reads_searched"]), 1)
    except (KeyError, ValueError, ZeroDivisionError):
        r["percent_matched"] = ""

    try:
        r["percent_merged"] = round(100 * int(r["merged_reads"]) / int(r["read_pairs"]), 1)
    except (KeyError, ValueError, ZeroDivisionError):
        r["percent_merged"] = ""

# ---- flags: combine the FASTQ checks with the later steps -------------------
with open(args.fastq_checks, newline="") as fh:
    fq = {c["sample"]: c for c in csv.DictReader(fh)}

for r in rows:
    notes = []
    check = fq.get(r["sample"], {})
    status = check.get("status", "PASS") or "PASS"
    if check.get("problems"):
        notes.append(check["problems"])
    if r.get("note"):
        status = "FAIL"
        if not notes:
            notes.append(r["note"])
    else:
        if r["percent_merged"] != "" and r["percent_merged"] < args.min_merge_rate:
            notes.append(f"only {r['percent_merged']}% of read pairs merged (expected >= {args.min_merge_rate:g}%)")
        if r["percent_matched"] != "" and r["percent_matched"] < args.min_percent_matched:
            notes.append(f"only {r['percent_matched']}% of reads matched a gene (expected >= {args.min_percent_matched:g}%)"
                         " - check the tag (up/down) and flanking sequences")
        if notes and status == "PASS":
            status = "WARN"
    r["qc_status"] = status
    r["qc_notes"] = "; ".join(notes)

cols = ["sample", "tag", "qc_status", "read_pairs", "merged_reads", "percent_merged", "after_dedup",
        "reads_searched", "no_barcode_found", "barcode_not_in_reference", "matched_to_gene",
        "percent_matched", "qc_notes"]

# the pipeline prints this list at the end of the run
with open("samples_to_check.txt", "w") as out:
    for r in rows:
        if r["qc_status"] != "PASS":
            out.write(f"{r['qc_status']}  {r['sample']}: {r['qc_notes']}\n")

with open(args.out, "w", newline="") as out:
    w = csv.DictWriter(out, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

# ---- the same numbers for the MultiQC report -------------------------------
with open("barcount_summary_mqc.tsv", "w") as out:
    out.write("# id: 'barcount_summary'\n"
              "# section_name: 'Barcode counting summary'\n"
              "# description: 'Reads left after each step, per sample. A low percent_matched often means "
              "the wrong tag (up/down) was set for the sample.'\n"
              "# plot_type: 'table'\n")
    out.write("\t".join(["Sample"] + cols[1:]) + "\n")
    for r in rows:
        out.write("\t".join([r["sample"]] + [str(r.get(c, "")) for c in cols[1:]]) + "\n")


def as_int(r, key, default=0):
    try:
        return int(r.get(key, default))
    except (TypeError, ValueError):
        return default


fate_cols = ["matched_to_gene", "barcode_not_in_reference", "no_barcode_found",
             "duplicates_removed", "not_merged"]
with open("read_fate_mqc.tsv", "w") as out:
    out.write("# id: 'read_fate'\n"
              "# section_name: 'What happened to the reads'\n"
              "# description: 'Each read pair ends up in one of these groups.'\n"
              "# plot_type: 'bargraph'\n"
              "# pconfig:\n"
              "#    id: 'read_fate_plot'\n"
              "#    title: 'What happened to the reads'\n"
              "#    ylab: 'Read pairs'\n")
    out.write("\t".join(["Sample"] + fate_cols) + "\n")
    for r in rows:
        if r.get("note"):
            continue
        pairs, merged = as_int(r, "read_pairs"), as_int(r, "merged_reads")
        dedup = as_int(r, "after_dedup", merged)
        vals = [as_int(r, "matched_to_gene"), as_int(r, "barcode_not_in_reference"),
                as_int(r, "no_barcode_found"), merged - dedup, pairs - merged]
        out.write("\t".join([r["sample"]] + [str(v) for v in vals]) + "\n")
