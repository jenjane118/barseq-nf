#!/usr/bin/env python3
"""
Quality checks that use the PAIRING of UpTag and DownTag samples.

Each DNA sample is sequenced twice: one PCR for the UpTag barcodes and one for
the DownTag barcodes. For every gene x DNA sample this script:

  1. Single-tag genes: notes which genes have only an UpTag or only a DownTag
     barcode in the library (taken from the barcode tables). Their counts come
     from one tag only, and they can't be checked for discordance.
  2. Low count: sums the UpTag and DownTag reads (one tag only, for single-tag
     genes) and flags the gene x DNA sample if the sum is below --low_count.
  3. Tag discordance: compares the two tags' frequencies (reads / total reads
     of that tag's sample). log_ratio = ln(up freq + 0.5/up total)
     - ln(down freq + 0.5/down total). Within each DNA sample this is turned
     into a robust z-score, (log_ratio - median) / MAD, with the MAD scaled by
     1.4826 as in R's mad(). |z| > --discordance flags the gene x DNA sample:
     one tag's PCR may have failed for that gene in that sample.

This follows the checks in strain_lag_stage_classification.R (lag-phase
analysis), without anything specific to that experiment.

Outputs (in the current folder):
  tag_qc_long.csv           one row per gene x DNA sample, with all values and flags
  counts_summed.csv         one row per gene: tags_in_library, then UpTag + DownTag reads
                            for each DNA sample, then <sample>_low_count and
                            <sample>_tag_discordant (TRUE/FALSE) for each DNA sample
  single_tag_genes.csv      genes with only one tag in the library
  tag_qc_summary.csv        per DNA sample: numbers flagged, median and MAD
  tag_qc_summary_mqc.tsv    the same, for the MultiQC report
  tag_discordance_z.png     histograms of the z-scores, to check the threshold
"""
import argparse
import sys

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--pairs", required=True, help="CSV: sample,tag,dna_sample")
ap.add_argument("--uptag_counts", help="counts_uptag.csv from the pipeline")
ap.add_argument("--downtag_counts", help="counts_downtag.csv from the pipeline")
ap.add_argument("--uptag_reference", required=True, help="cleaned UpTag barcode table (gene,barcode)")
ap.add_argument("--downtag_reference", required=True, help="cleaned DownTag barcode table (gene,barcode)")
ap.add_argument("--low_count", type=float, default=20)
ap.add_argument("--discordance", type=float, default=3)
ap.add_argument("--pseudocount", type=float, default=0.5)
args = ap.parse_args()

MAD_SCALE = 1.4826   # makes the MAD comparable to a standard deviation, as R's mad() does


def read_reference(path):
    ref = pd.read_csv(path, header=None, names=["gene", "barcode"], dtype=str)
    return set(ref["gene"])


def read_counts(path):
    if not path:
        return None
    df = pd.read_csv(path, dtype={"barcode": str, "gene": str})
    return df.drop(columns=["barcode"]).groupby("gene").sum()   # one barcode per gene; sum would merge any repeats


# ---- which genes have which tags in the library --------------------------------
up_genes, down_genes = read_reference(args.uptag_reference), read_reference(args.downtag_reference)
all_genes = sorted(up_genes | down_genes)
tags_in_library = pd.Series(
    ["both" if (g in up_genes and g in down_genes) else ("uptag_only" if g in up_genes else "downtag_only")
     for g in all_genes], index=all_genes, name="tags_in_library")

pd.DataFrame({"gene": tags_in_library.index, "tags_in_library": tags_in_library.values}) \
    .query("tags_in_library != 'both'").to_csv("single_tag_genes.csv", index=False)

# ---- pairing -----------------------------------------------------------------------
pairs = pd.read_csv(args.pairs, dtype=str)
pairs = pairs[pairs["dna_sample"].notna() & (pairs["dna_sample"].str.strip() != "")]
up = read_counts(args.uptag_counts)
down = read_counts(args.downtag_counts)

rows, summary = [], []
for dna, grp in pairs.groupby("dna_sample", sort=False):
    up_s = grp.loc[grp["tag"] == "up", "sample"].tolist()
    dn_s = grp.loc[grp["tag"] == "down", "sample"].tolist()
    up_s, dn_s = (up_s[0] if up_s else None), (dn_s[0] if dn_s else None)

    have_up = up is not None and up_s in up.columns
    have_dn = down is not None and dn_s in down.columns
    up_reads = up[up_s].reindex(all_genes) if have_up else pd.Series(np.nan, index=all_genes)
    dn_reads = down[dn_s].reindex(all_genes) if have_dn else pd.Series(np.nan, index=all_genes)
    # a gene missing from a tag's barcode table has no reads for that tag (not zero)
    up_reads[~up_reads.index.isin(up_genes)] = np.nan
    dn_reads[~dn_reads.index.isin(down_genes)] = np.nan

    up_total = up[up_s].sum() if have_up else np.nan
    dn_total = down[dn_s].sum() if have_dn else np.nan

    summed = up_reads.fillna(0) + dn_reads.fillna(0)
    summed[up_reads.isna() & dn_reads.isna()] = np.nan

    # discordance: only where both tags exist and both samples have reads
    if have_up and have_dn and up_total > 0 and dn_total > 0:
        log_ratio = (np.log(up_reads / up_total + args.pseudocount / up_total)
                     - np.log(dn_reads / dn_total + args.pseudocount / dn_total))
    else:
        log_ratio = pd.Series(np.nan, index=all_genes)
    med = np.nanmedian(log_ratio) if log_ratio.notna().any() else np.nan
    mad = MAD_SCALE * np.nanmedian(np.abs(log_ratio - med)) if log_ratio.notna().any() else np.nan
    z_unavailable = log_ratio.isna() | (not (mad > 0))
    z = pd.Series(np.where(z_unavailable, np.nan, (log_ratio - med) / (mad if mad > 0 else 1)), index=all_genes)
    discordant = (~z_unavailable) & (z.abs() > args.discordance)
    low = summed.notna() & (summed < args.low_count)

    df = pd.DataFrame({
        "gene": all_genes,
        "dna_sample": dna,
        "uptag_sample": up_s or "",
        "downtag_sample": dn_s or "",
        "tags_in_library": tags_in_library.values,
        "uptag_reads": up_reads.values,
        "downtag_reads": dn_reads.values,
        "summed_reads": summed.values,
        "low_count": low.values,
        "log_ratio": log_ratio.values,
        "log_ratio_z": z.values,
        "z_unavailable": z_unavailable.values,
        "tag_discordant": discordant.values,
    })
    rows.append(df)

    both = df["tags_in_library"] == "both"
    summary.append({
        "dna_sample": dna, "uptag_sample": up_s or "", "downtag_sample": dn_s or "",
        "genes": len(df),
        "low_count": int(df["low_count"].sum()),
        "tag_discordant": int(df["tag_discordant"].sum()),
        "low_count_or_discordant": int((df["low_count"] | df["tag_discordant"]).sum()),
        "percent_flagged": round(100 * (df["low_count"] | df["tag_discordant"]).sum() / len(df), 1),
        "z_unavailable_two_tag_genes": int((df["z_unavailable"] & both).sum()),
        "median_log_ratio": round(med, 4) if pd.notna(med) else "",
        "mad_log_ratio": round(mad, 4) if pd.notna(mad) else "",
        "note": "" if (have_up and have_dn) else
                f"only the {'UpTag' if have_up else 'DownTag'} sample is available: no discordance check",
    })

if not rows:
    sys.exit("No DNA samples to check: the dna_sample column is empty for every sample.")

long = pd.concat(rows, ignore_index=True)
for c in ["uptag_reads", "downtag_reads", "summed_reads"]:
    long[c] = long[c].astype("Int64")
long.to_csv("tag_qc_long.csv", index=False, float_format="%.6g")

# one row per gene: the counts for every DNA sample together (easy to take as a count
# matrix), then the flags for every DNA sample, so each user can decide what to exclude
order = list(dict.fromkeys(long["dna_sample"]))
wide = lambda col: long.pivot(index="gene", columns="dna_sample", values=col)[order]
summed = wide("summed_reads")
low = wide("low_count").add_suffix("_low_count")
disc = wide("tag_discordant").add_suffix("_tag_discordant")
table = pd.concat([tags_in_library.reindex(summed.index), summed, low, disc], axis=1)
table.index.name = "gene"
table.to_csv("counts_summed.csv")

summ = pd.DataFrame(summary)
summ.to_csv("tag_qc_summary.csv", index=False)
with open("tag_qc_summary_mqc.tsv", "w") as out:
    out.write("# id: 'tag_qc'\n"
              "# section_name: 'UpTag / DownTag checks'\n"
              f"# description: 'Per DNA sample: gene x sample cells with fewer than {args.low_count:g} reads "
              f"(UpTag + DownTag), and cells where the two tags disagree (|robust z| > {args.discordance:g}). "
              f"{(tags_in_library != 'both').sum()} genes have only one tag in the library.'\n"
              "# plot_type: 'table'\n")
    cols = ["uptag_sample", "downtag_sample", "low_count", "tag_discordant", "low_count_or_discordant", "percent_flagged"]
    out.write("\t".join(["Sample"] + cols) + "\n")
    for _, r in summ.iterrows():
        out.write("\t".join([str(r["dna_sample"])] + [str(r[c]) for c in cols]) + "\n")

# ---- histogram of z-scores, to check the threshold --------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    z = long.loc[~long["z_unavailable"], "log_ratio_z"].clip(-25, 25)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.hist(z, bins=200, color="#3a3a3a")
    for x in (-args.discordance, args.discordance):
        ax.axvline(x, color="#e0533a", lw=1.5)
    ax.set_yscale("log")
    ax.set_xlabel("UpTag/DownTag log-ratio, robust z-score within each DNA sample (clipped at ±25)")
    ax.set_ylabel("gene x sample cells (log scale)")
    ax.set_title(f"Tag discordance: {int(long['tag_discordant'].sum()):,} cells beyond ±{args.discordance:g} (red lines)",
                 loc="left", fontsize=11)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig("tag_discordance_z.png", dpi=150)
except ImportError:
    print("matplotlib not available: no histogram made")

print(summ[["dna_sample", "low_count", "tag_discordant", "low_count_or_discordant", "percent_flagged"]].to_string(index=False))
