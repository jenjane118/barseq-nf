#!/usr/bin/env python3
"""
Do PCR duplicates keep both UMIs, or only one?

In the merged read, UMI 1 is at positions 5-8 from the start, the barcode sits
between the two flanking sequences, and UMI 2 is the 4 bases just before the last
4 bases of the read (positions 79-82 when the barcode is 20 bases long). If the UMI pair is attached once and then copied,
duplicates share BOTH UMIs. If the UMI primers keep adding fresh UMIs during
amplification, copies share only ONE UMI with their template, and reads of the
same barcode will share a single UMI far more often than chance.

First, sequencing duplicates are set aside: identical reads from neighbouring
clusters on the same flow-cell tile (within --optical_distance pixels). These are
made on the sequencer, not by PCR, and are common on patterned flow cells.

Then it counts, among the remaining reads with the same barcode, how many pairs
share UMI 1 only, UMI 2 only, or both, and compares that with chance (UMIs
shuffled between reads). Run it on a merged FASTQ, BEFORE deduplication, e.g. one saved
with --save_merged_reads (results/01_merged_reads/<sample>.assembled.fastq).

usage:
    python3 ~/pipelines/barseq-nf/tools/check_umi_duplicates.py results/01_merged_reads/STI9415A1_S63.assembled.fastq
    python3 ~/pipelines/barseq-nf/tools/check_umi_duplicates.py merged.fastq --tag down       # DownTag sample

UMI positions can be changed with --umi1 (counted from the start) and
--umi2_from_end (counted from the end of the read).
Only plain Python is needed.
"""
import argparse
import gzip
import random
from collections import Counter

ap = argparse.ArgumentParser()
ap.add_argument("fastq")
ap.add_argument("--tag", choices=["up", "down"], default="up")
ap.add_argument("--umi1", default="5-8", help="UMI 1 position from the start of the read (1-based)")
ap.add_argument("--umi2_from_end", default="5-8", help="UMI 2 position counted from the END of the read (1 = last base)")
ap.add_argument("--max_reads", type=int, default=0, help="stop after this many reads (0 = all)")
ap.add_argument("--shuffles", type=int, default=20, help="how many shuffles to estimate chance (more = slower, more precise)")
ap.add_argument("--optical_distance", type=int, default=2500,
                help="identical reads closer than this (pixels, same tile) count as one sequencing duplicate")
args = ap.parse_args()


def span(text):
    a, b = (int(x) for x in text.split("-"))
    return slice(a - 1, b)


FLANKS = {"up": ("CAAGCTAAGATATC", "TTTAAATGCGAAGTAA"), "down": ("AGTGTCGAAAAGTATC", "TTTAAAATCCCCCCTA")}
left, right = FLANKS[args.tag]
umi1 = span(args.umi1)
e1, e2 = (int(x) for x in args.umi2_from_end.split("-"))       # e.g. 5-8 from the end
umi2 = slice(-e2, -e1 + 1 if e1 > 1 else None)
opener = gzip.open if args.fastq.endswith(".gz") else open

def position(header):
    """flow cell, lane, tile, x, y from an Illumina read name, or None"""
    f = header[1:].split()[0].split(":")
    try:
        return (f[2], f[3], f[4]), int(f[5]), int(f[6])
    except (IndexError, ValueError):
        return None


raw, total = [], 0
with opener(args.fastq, "rt") as fh:
    header = ""
    for i, line in enumerate(fh):
        if i % 4 == 0:
            header = line
            continue
        if i % 4 != 1:
            continue
        total += 1
        s = line.strip()
        a = s.find(left)
        b = s.find(right, a + len(left)) if a >= 0 else -1
        if a >= 0 and b > a:                  # both flanks found, exactly
            raw.append((s, position(header), (s[a + len(left):b], s[umi1], s[umi2])))
        if args.max_reads and total >= args.max_reads:
            break

# set aside sequencing (neighbouring-cluster) duplicates: keep one read per group
by_seq = {}
for s, pos, key in raw:
    by_seq.setdefault(s, []).append((pos, key))
reads, optical = [], 0
d2 = args.optical_distance ** 2
for s, items in by_seq.items():
    kept = []
    for pos, key in items:
        near = pos is not None and any(
            k is not None and k[0] == pos[0] and (k[1] - pos[1]) ** 2 + (k[2] - pos[2]) ** 2 <= d2
            for k in kept)
        if near:
            optical += 1
        else:
            kept.append(pos)
            reads.append(key)


def pairs(counter):
    return sum(n * (n - 1) // 2 for n in counter.values())


def tally(rs):
    """pairs with the same barcode; pairs sharing UMI 1 only, UMI 2 only, both;
    and reads that dedup on barcode + both UMIs would remove"""
    same_bc = pairs(Counter(r[0] for r in rs))
    s1 = pairs(Counter((r[0], r[1]) for r in rs))
    s2 = pairs(Counter((r[0], r[2]) for r in rs))
    groups = Counter(rs)
    both = pairs(groups)
    removed = len(rs) - len(groups)
    return same_bc, s1 - both, s2 - both, both, removed


if len(raw) < 100:
    raise SystemExit(f"Only {len(raw)} of {total:,} reads have both {args.tag}tag flanking sequences. "
                     f"Is this the right file (merged reads, before dedup) and the right --tag?")

# show two reads with the parts marked, so the UMI positions can be checked by eye
print("Example reads, as  [UMI 1] ... flank [barcode] flank ... [UMI 2] ...  - check the UMIs are where you expect:")
for s, _, _ in raw[:2]:
    a = s.find(left)
    b = s.find(right, a + len(left))
    u2s = len(s) + umi2.start
    u2e = len(s) + umi2.stop if umi2.stop is not None else len(s)
    print("  " + s[:umi1.start] + "[" + s[umi1] + "]" + s[umi1.stop:a].lower() + left + "[" + s[a + len(left):b] + "]"
          + right + s[b + len(right):u2s].lower() + "[" + s[u2s:u2e] + "]" + s[u2e:])
print()

import math
import statistics

observed = tally(reads)
random.seed(1)
sims = []
u1 = [r[1] for r in reads]
u2 = [r[2] for r in reads]
for _ in range(args.shuffles):
    random.shuffle(u1)
    random.shuffle(u2)
    sims.append(tally([(r[0], a, b) for r, a, b in zip(reads, u1, u2)]))
expected = [statistics.mean(s[k] for s in sims) for k in range(5)]
spread = [statistics.stdev(s[k] for s in sims) if len(sims) > 1 else 0 for k in range(5)]
excess = [observed[k] - expected[k] for k in range(5)]


def noise(k):
    """chance variation: the larger of the shuffle-to-shuffle spread and Poisson noise"""
    return max(spread[k], math.sqrt(max(expected[k], 1)))


def clear_excess(k):
    """excess well beyond chance variation (more than 4x the noise)"""
    return excess[k] > 4 * noise(k) + 5


print(f"{total:,} reads read; {len(raw):,} have both {args.tag}tag flanking sequences exactly")
print(f"{optical:,} sequencing (neighbouring-cluster) duplicates set aside "
      f"({100 * optical / max(len(raw), 1):.1f}%); {len(reads):,} reads analysed")
print(f"pairs of reads with the same barcode: {observed[0]:,}   (chance estimated from {args.shuffles} shuffles)\n")
print(f"{'':20s}{'observed':>15s}{'expected by chance':>20s}{'excess':>13s}{'excess / noise':>16s}")
for k, name in [(1, "share UMI 1 only"), (2, "share UMI 2 only"), (3, "share both UMIs")]:
    print(f"{name:20s}{observed[k]:>15,}{expected[k]:>20,.0f}{excess[k]:>+13,.0f}{excess[k] / noise(k):>16.1f}")
print("(excess / noise: about 4 or more means a real effect; below 2 is within chance variation)")

# ---- in reads: what dedup on barcode + both UMIs removes -----------------------
n = len(reads)
removed, chance_removed = observed[4], expected[4]
real_dups = max(removed - chance_removed, 0)
print(f"\nDedup on barcode + both UMIs would remove {removed:,} reads ({100 * removed / n:.2f}% of reads):")
print(f"  about {min(chance_removed, removed):,.0f} ({100 * min(chance_removed, removed) / max(removed, 1):.0f}%) are expected by chance: "
      f"separate molecules that got the same UMI pair")
print(f"  about {real_dups:,.0f} ({100 * real_dups / max(removed, 1):.0f}%) look like real duplicates "
      f"= {100 * real_dups / n:.2f}% of all reads")

# ---- verdict ---------------------------------------------------------------------
# Re-randomisation adds fresh UMIs at BOTH ends, so it shows up as a clear excess in
# BOTH "UMI 1 only" and "UMI 2 only", of a size similar to the real duplicates.
single_excess = excess[1] + excess[2]
rerandomised = clear_excess(1) and clear_excess(2) and single_excess > 0.5 * max(excess[3], 1)
# could a one-UMI excess as big as the both-UMI excess have been seen? if not, can't tell
detectable = 4 * math.sqrt(noise(1) ** 2 + noise(2) ** 2) + 5
print()
if not rerandomised and excess[3] < 2 * detectable:
    if n >= 1_000_000:
        print("Verdict: can't tell whether UMIs are re-randomised. The one-UMI comparison is too\n"
              "noisy, even at this depth: pair counts are dominated by the most abundant barcodes.\n"
              "The read numbers above are the reliable part of this output.")
    else:
        print("Verdict: too few duplicates to tell whether UMIs are re-randomised.\n"
              "Run this on a full-size sample (all reads, merged, before dedup).")
elif not clear_excess(3) and not (clear_excess(1) or clear_excess(2)):
    print("Verdict: no duplication beyond chance can be detected in this sample.")
elif rerandomised:
    print("Verdict: PCR duplicates often share only ONE UMI, at both ends: UMIs look partly\n"
          "re-randomised during the UMI PCR, so whole-sequence dedup misses some PCR copies.")
    print(f"  Scale: the one-UMI excess is {single_excess:,.0f} pairs against {excess[3]:,.0f} for both UMIs.")
else:
    print("Verdict: no clear sign of UMI re-randomisation. Real duplicates share BOTH UMIs,\n"
          "so whole-sequence dedup can collapse them.")
    for k in (1, 2):
        if clear_excess(k):
            print(f"  (Small one-sided excess for UMI {k} only. Re-randomisation would affect both UMIs,\n"
                  f"  so this is more likely sequencing errors in the other UMI of true duplicates.)")
if real_dups / n < 0.02 and not rerandomised:
    print(f"\nIn practice: real duplicates are only ~{100 * real_dups / n:.1f}% of reads, so PCR duplication is low and\n"
          "how dedup handles it changes the counts very little.")
if removed and chance_removed / removed > 0.5:
    print("Most reads that dedup removes are chance matches: dedup mainly removes separate molecules,\n"
          "which undercounts abundant barcodes.")
