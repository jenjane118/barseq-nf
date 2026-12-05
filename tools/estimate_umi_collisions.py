#!/usr/bin/env python3
"""
How many of the reads that deduplication removes are real PCR duplicates, and how
many are UMI collisions?

Deduplication removes a read when another read has the same barcode AND the same
two UMIs. That happens for two reasons:

  real duplicate  - two reads are copies of the same DNA molecule (PCR copies).
  UMI collision   - two DIFFERENT molecules of the same strain happened to get the
                    same pair of UMIs. With 4 + 4 random bases there are only 65,536
                    possible pairs (fewer in practice, because some bases are used
                    more than others), so an abundant strain runs out of pairs.

The two can't be told apart read by read, but they can be counted:

  1. From all reads, measure how often each UMI sequence is used. This gives the
     chance that a molecule gets any particular UMI pair.
  2. For each strain, count the different UMI pairs seen (D). Ask: how many
     separate molecules (M) would we need to see D different pairs, given those
     chances? This is the "birthday problem" run backwards: if a room shows 300
     different birthdays, how many people must be in it?
  3. Then  collisions = M - D  and  real duplicates = reads - M.

As a check, the UMIs are also shuffled between reads (which destroys real
duplicates but keeps UMI usage and strain sizes) and the matches are counted.
That treats every read as a separate molecule, so it is a slight upper limit
on the collisions.

The result is also broken down by strain abundance. Real PCR duplication should
hit every strain at about the same rate. Collisions should grow with abundance.

Assumptions
  - Copies of a molecule keep BOTH UMIs (check with check_umi_duplicates.py).
  - UMI usage is the same for every strain, and the two UMIs are independent.
  - The totals and the abundance groups are reliable. The per-strain estimates in
    _per_barcode.csv are rough for the most abundant strains: don't use them as
    corrected counts.
  - Identical reads from neighbouring clusters on the flow cell (made by the
    sequencer, not PCR) are set aside first and reported separately.

Input: merged reads BEFORE deduplication, e.g. results/01_merged_reads/*.assembled.fastq
(run the pipeline with --save_merged_reads). Several files can be given at once.

usage:
    python3 estimate_umi_collisions.py results/01_merged_reads/STI9415A2*.assembled.fastq
    python3 estimate_umi_collisions.py --tag down sampleA19.assembled.fastq --out A19
    python3 estimate_umi_collisions.py merged/*.fastq.gz --out umi_check     # many samples

Other read layouts: --left_flank / --right_flank (sequences either side of the barcode),
--umi1 (positions from the start of the read) and --umi2_from_end (positions from the end).

Writes <out>_summary.csv (one row per file), <out>_by_abundance.csv,
<out>_per_barcode.csv and, if matplotlib is installed, <out>_<sample>.png.
Needs numpy.
"""
import argparse
import csv
import gzip
import os
import random
import sys
from collections import Counter

import numpy as np

FLANKS = {"up": ("CAAGCTAAGATATC", "TTTAAATGCGAAGTAA"),
          "down": ("AGTGTCGAAAAGTATC", "TTTAAAATCCCCCCTA")}

ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                             formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("fastq", nargs="+", help="merged FASTQ file(s), before dedup (.gz is fine)")
ap.add_argument("--tag", choices=["up", "down"], default="up", help="sets the flanking sequences (default up)")
ap.add_argument("--left_flank", help="sequence just before the barcode (overrides --tag)")
ap.add_argument("--right_flank", help="sequence just after the barcode (overrides --tag)")
ap.add_argument("--umi1", default="5-8", help="UMI 1 position from the start of the read, 1-based (default 5-8)")
ap.add_argument("--umi2_from_end", default="5-8",
                help="UMI 2 position counted from the END of the read, 1 = last base (default 5-8)")
ap.add_argument("--optical_distance", type=int, default=2500,
                help="identical reads on the same tile closer than this (pixels) are sequencer "
                     "duplicates and are set aside; 0 = don't (default 2500)")
ap.add_argument("--shuffles", type=int, default=10, help="shuffles for the check (default 10)")
ap.add_argument("--groups", type=int, default=10, help="abundance groups, by number of strains (default 10)")
ap.add_argument("--max_reads", type=int, default=0, help="stop after this many reads per file (0 = all)")
ap.add_argument("--out", default="umi_collisions", help="prefix for output files (default umi_collisions)")
ap.add_argument("--no_plot", action="store_true", help="don't draw the plot")
args = ap.parse_args()

left = args.left_flank or FLANKS[args.tag][0]
right = args.right_flank or FLANKS[args.tag][1]
a1, b1 = (int(x) for x in args.umi1.split("-"))
e1, e2 = (int(x) for x in args.umi2_from_end.split("-"))


def sample_name(path):
    name = os.path.basename(path)
    for ext in (".gz", ".fastq", ".fq", ".assembled"):
        if name.endswith(ext):
            name = name[: -len(ext)]
    return name


def read_fastq(path):
    """(sequence, tile position, barcode, umi1, umi2) for reads with both flanks"""
    opener = gzip.open if path.endswith(".gz") else open
    out, total = [], 0
    with opener(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            s = fh.readline().strip()
            fh.readline()
            fh.readline()
            total += 1
            i = s.find(left)
            j = s.find(right, i + len(left)) if i >= 0 else -1
            if i >= 0 and j > i and len(s) >= e2 + b1:
                f = header[1:].split()[0].split(":")
                try:
                    pos = ((f[2], f[3], f[4]), int(f[5]), int(f[6]))
                except (IndexError, ValueError):
                    pos = None
                u2 = s[len(s) - e2: len(s) - e1 + 1]
                out.append((s, pos, s[i + len(left): j], s[a1 - 1: b1], u2))
            if args.max_reads and total >= args.max_reads:
                break
    return out, total


def drop_sequencer_duplicates(raw):
    """keep one read per group of identical reads from neighbouring clusters"""
    if args.optical_distance <= 0:
        return [r[2:] for r in raw], 0
    d2 = args.optical_distance ** 2
    by_seq = {}
    for s, pos, bc, u1, u2 in raw:
        by_seq.setdefault(s, []).append((pos, (bc, u1, u2)))
    kept, dropped = [], 0
    for items in by_seq.values():
        seen = []
        for pos, key in items:
            if pos is not None and any(p[0] == pos[0] and (p[1] - pos[1]) ** 2 + (p[2] - pos[2]) ** 2 <= d2
                                       for p in seen):
                dropped += 1
            else:
                seen.append(pos)
                kept.append(key)
    return kept, dropped


def pair_chances(reads):
    """chance of each UMI pair, from how often each UMI 1 and UMI 2 is used.
    Returns the chances grouped into bins (value, how many pairs) to keep it fast."""
    f1 = Counter(r[1] for r in reads)
    f2 = Counter(r[2] for r in reads)
    n = len(reads)
    p1 = np.array(list(f1.values()), float) / n
    p2 = np.array(list(f2.values()), float) / n
    p = np.outer(p1, p2).ravel()               # pairs never seen have chance ~0 and add nothing
    # group similar chances: 2000 bins on a log scale, keeping each bin's mean
    lp = np.log(p)
    edges = np.linspace(lp.min(), lp.max() + 1e-9, 2001)
    idx = np.digitize(lp, edges) - 1
    count = np.bincount(idx, minlength=2000).astype(float)
    total = np.bincount(idx, weights=p, minlength=2000)
    keep = count > 0
    return total[keep] / count[keep], count[keep], 1.0 / np.sum(p ** 2)


def expected_distinct(m, pv, pc):
    """expected number of different UMI pairs among m molecules (m: array, one per strain)"""
    log_miss = np.log1p(-pv)                   # log of (1 - p)
    out = np.empty(len(m))
    for start in range(0, len(m), 500):        # in chunks to save memory
        mm = m[start:start + 500, None]
        out[start:start + 500] = (pc * -np.expm1(mm * log_miss)).sum(axis=1)
    return out


def molecules(n_reads, n_distinct, pv, pc):
    """for each strain, the number of molecules M that would give n_distinct different
    pairs (the birthday problem backwards). Never more than the number of reads."""
    n = n_reads.astype(float)
    d = n_distinct.astype(float)
    lo, hi = d.copy(), n.copy()
    at_max = expected_distinct(hi, pv, pc) <= d         # no sign of real duplicates
    for _ in range(50):                                  # bisection
        mid = (lo + hi) / 2
        low = expected_distinct(mid, pv, pc) < d
        lo = np.where(low, mid, lo)
        hi = np.where(low, hi, mid)
    m = (lo + hi) / 2
    return np.where(at_max, n, m)


def shuffle_check(reads, rng):
    """reads dedup would remove if UMIs were handed out at random to every read"""
    bcs = [r[0] for r in reads]
    u1 = [r[1] for r in reads]
    u2 = [r[2] for r in reads]
    out = []
    for _ in range(args.shuffles):
        rng.shuffle(u1)
        rng.shuffle(u2)
        out.append(len(reads) - len(set(zip(bcs, u1, u2))))
    return float(np.mean(out)) if out else float("nan")


def pct(a, b):
    return 100.0 * a / b if b else 0.0


summary_rows, group_rows, barcode_rows = [], [], []
rng = random.Random(1)

for path in args.fastq:
    name = sample_name(path)
    raw, total = read_fastq(path)
    if len(raw) < 100:
        print(f"{name}: only {len(raw):,} of {total:,} reads have both flanking sequences - "
              f"is this the right file and the right --tag? Skipped.\n", file=sys.stderr)
        continue
    reads, seq_dups = drop_sequencer_duplicates(raw)
    n = len(reads)

    reads_per_bc = Counter(r[0] for r in reads)
    pairs_per_bc = Counter(bc for bc, _, _ in set(reads))
    bcs = sorted(reads_per_bc, key=lambda b: reads_per_bc[b])
    nr = np.array([reads_per_bc[b] for b in bcs])
    nd = np.array([pairs_per_bc[b] for b in bcs])

    pv, pc, effective_pairs = pair_chances(reads)
    m = molecules(nr, nd, pv, pc)
    removed = nr - nd
    collisions = m - nd
    real = nr - m
    shuffled = shuffle_check(reads, rng)

    R, C, P = removed.sum(), collisions.sum(), real.sum()
    bases = Counter("".join(r[1] + r[2] for r in reads))
    base_txt = "  ".join(f"{b} {pct(bases[b], sum(bases.values())):.0f}%" for b in "ACGT")

    print(f"=== {name} ===")
    print(f"{total:,} reads; {len(raw):,} have both flanking sequences")
    print(f"{seq_dups:,} sequencer duplicates (identical reads from neighbouring clusters) set aside "
          f"({pct(seq_dups, len(raw)):.1f}%); {n:,} reads, {len(bcs):,} strains analysed")
    print(f"UMI base use: {base_txt}. The 65,536 possible UMI pairs behave like about "
          f"{effective_pairs:,.0f} equally likely pairs.")
    print(f"\nDedup (same barcode + same two UMIs) would remove {R:,} reads ({pct(R, n):.1f}% of reads):")
    print(f"  UMI collisions (different molecules, same UMIs by chance): {C:,.0f}  "
          f"= {pct(C, n):.1f}% of reads, {pct(C, R):.0f}% of those removed")
    print(f"  real duplicates (copies of the same molecule):              {P:,.0f}  "
          f"= {pct(P, n):.1f}% of reads, {pct(P, R):.0f}% of those removed")
    print(f"  check: with UMIs shuffled between reads, chance alone removes {shuffled:,.0f} reads "
          f"({pct(shuffled, n):.1f}%; slightly high, as it treats every read as a separate molecule)")
    if n < 500_000:
        print(f"  Note: only {n:,} reads. Collisions need deep sampling, so a small or pilot sample shows\n"
              f"  almost none. Use a full-size sample to judge what dedup does to your real data.")

    # by abundance: groups with equal numbers of strains, least to most abundant
    print(f"\nBy strain abundance ({args.groups} groups with equal numbers of strains):")
    print(f"{'reads per strain':>20s}{'removed':>10s}{'collisions':>12s}{'real dups':>11s}   (% of the group's reads)")
    for g, part in enumerate(np.array_split(np.arange(len(bcs)), args.groups), 1):
        if len(part) == 0:
            continue
        gr = nr[part].sum()
        row = dict(sample=name, group=g, strains=len(part),
                   min_reads=int(nr[part].min()), max_reads=int(nr[part].max()), reads=int(gr),
                   pct_removed=round(pct(removed[part].sum(), gr), 3),
                   pct_collisions=round(pct(collisions[part].sum(), gr), 3),
                   pct_real_duplicates=round(pct(real[part].sum(), gr), 3))
        group_rows.append(row)
        print(f"{row['min_reads']:>9,} - {row['max_reads']:<9,}{row['pct_removed']:>9.1f}%"
              f"{row['pct_collisions']:>11.1f}%{row['pct_real_duplicates']:>10.1f}%")
    print()

    summary_rows.append(dict(
        sample=name, reads=total, reads_with_flanks=len(raw),
        sequencer_duplicates=seq_dups, pct_sequencer_duplicates=round(pct(seq_dups, len(raw)), 3),
        reads_analysed=n, strains=len(bcs), effective_umi_pairs=round(effective_pairs),
        removed_by_dedup=int(R), pct_removed=round(pct(R, n), 3),
        collisions=round(C), pct_collisions=round(pct(C, n), 3),
        real_duplicates=round(P), pct_real_duplicates=round(pct(P, n), 3),
        pct_of_removed_that_are_collisions=round(pct(C, R), 1),
        shuffle_check_removed=round(shuffled), pct_shuffle_check=round(pct(shuffled, n), 3)))
    for b, a, d, mm in zip(bcs, nr, nd, m):
        barcode_rows.append(dict(sample=name, barcode=b, reads=int(a), umi_pairs_seen=int(d),
                                 removed_by_dedup=int(a - d), est_molecules=round(float(mm), 1),
                                 est_collisions=round(float(mm - d), 1),
                                 est_real_duplicates=round(float(a - mm), 1)))

    if not args.no_plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            print("(matplotlib not installed: no plot)\n")
            args.no_plot = True
        else:
            fig, ax = plt.subplots(figsize=(7, 4.5))
            ok = nr >= 20
            ax.scatter(nr[ok], 100 * removed[ok] / nr[ok], s=5, c="0.6", label="removed by dedup (each dot a strain)")
            # lines: averages over bins of abundance (single strains are too noisy)
            edges = np.unique(np.geomspace(20, nr.max() + 1, 16).astype(int))
            mids, col_pct, real_pct = [], [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                sel = (nr >= lo) & (nr < hi)
                if sel.sum() >= 5:
                    mids.append(np.sqrt(lo * hi))
                    col_pct.append(100 * collisions[sel].sum() / nr[sel].sum())
                    real_pct.append(100 * real[sel].sum() / nr[sel].sum())
            ax.plot(mids, col_pct, "o-", c="#E8833A", lw=2, ms=4, label="of which UMI collisions (estimated)")
            ax.plot(mids, real_pct, "o-", c="#2BA39A", lw=2, ms=4, label="of which real duplicates (estimated)")
            ax.set_xscale("log")
            ax.set_xlabel("reads per strain")
            ax.set_ylabel("% of the strain's reads")
            ax.set_title(name)
            ax.legend(frameon=False, fontsize=8)
            fig.tight_layout()
            fig.savefig(f"{args.out}_{name}.png", dpi=150)
            plt.close(fig)


def write(rows, suffix):
    if rows:
        with open(f"{args.out}_{suffix}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


write(summary_rows, "summary")
write(group_rows, "by_abundance")
write(barcode_rows, "per_barcode")
if summary_rows:
    print(f"Written: {args.out}_summary.csv, {args.out}_by_abundance.csv, {args.out}_per_barcode.csv"
          + ("" if args.no_plot else f", {args.out}_<sample>.png"))
