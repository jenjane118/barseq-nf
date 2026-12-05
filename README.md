# barseq-nf

Counts barcodes in bar-seq sequencing reads, giving the abundance of each strain (gene deletion) in each sample.

For every sample, the pipeline:

1. **Checks the raw files**: R1 and R2 both present and complete, the same number of reads, read names that match (a true pair), and read lengths and quality that look like the other samples
2. **Runs fastp** for a QC report and **trims leftover Illumina adapters** (you can turn trimming off)
3. **Merges** the paired reads (R1 + R2) into one read with **PEAR**
4. **Optionally removes duplicate reads** with **seqkit**. This is **off by default**; turn it on with `--dedup`. See [Why deduplication is off by default](#why-deduplication-is-off-by-default)
5. **Finds the barcode** between the flanking sequences and **matches it to a gene** with **barcount.py** ([Bähler lab](https://github.com/Bahler-Lab/barcount))
6. Builds **one table of counts** with a column for each sample, a **summary** of how many reads passed each step, and one **MultiQC report** for the whole run

Samples run in parallel. Everything is installed automatically.

**UpTag / DownTag checks** (only with a `dna_sample` column)

| Option | Default | What it does |
|---|---|---|
| `--low_count_threshold N` | `20` | Flag gene × DNA sample cells with fewer UpTag + DownTag reads than this |
| `--discordance_threshold Z` | `3` | Flag cells where the UpTag/DownTag robust z-score is beyond ±Z |
| `--tag_qc false` | on | Skip these checks even if the samplesheet has a `dna_sample` column |

---

## 1. One-time setup (Mac)

You only do this once per computer. Open the **Terminal** app.

**a. Install conda** (skip this if `conda --version` already prints a version number).
Download and run the Miniforge installer for Mac from <https://conda-forge.org/download/>, then **close and reopen Terminal**.

**b. Make an environment containing Nextflow** (this also installs the right version of Java):

```bash
conda create -y -n nextflow -c conda-forge -c bioconda nextflow=26.04.4
```

**c. Test it:**

```bash
conda activate nextflow
nextflow -version
```

If you see `CondaError: Run 'conda init' before 'conda activate'`, run `conda init zsh`, close and reopen Terminal, then try again.

**d. Get the pipeline.** Either way works; the results are the same.

- **Let Nextflow fetch it from GitHub (simplest).** Nothing to download by hand: use `jenjane118/barseq-nf` in place of a path in every command, e.g. `nextflow run jenjane118/barseq-nf -profile test`. The first time, Nextflow copies the code to `~/.nextflow/assets/jenjane118/barseq-nf`, and uses that copy from then on. To get the latest version later, run `nextflow pull jenjane118/barseq-nf`. To make a run use one exact version, add `-r <tag or commit>`.
- **Or keep your own copy.** `git clone https://github.com/jenjane118/barseq-nf ~/pipelines/barseq-nf` (or download the ZIP from GitHub and unzip it there), and run `~/pipelines/barseq-nf/main.nf`. Handy if you want to read or change the code.

Either way, this gets only the pipeline's code. The software it runs (fastp, PEAR, seqkit, Python, MultiQC) is installed separately, the first time it runs: see [Where the software comes from](#where-the-software-comes-from-conda-or-singularity) below.

**e. Run the built-in test** (the first run takes about 10 minutes while it installs fastp, PEAR, seqkit, MultiQC and Python; later runs start straight away). The software is installed in a hidden folder in your home folder, `~/.barseq-nf/conda_envs`, not in the pipeline folder, so you can move or update the pipeline without reinstalling. On the HPC, if your home space is small, change `cacheDir` in `nextflow.config` to a project folder:

```bash
conda activate nextflow
nextflow run jenjane118/barseq-nf -profile test       # GitHub copy
# or: nextflow run ~/pipelines/barseq-nf/main.nf -profile test   (your own copy)
```

The test has worked if it ends with `Done!`. You'll find the results in `results_test/` in the folder you ran it from.

### Where the software comes from: conda or Singularity

Getting the pipeline (step d) gives you only its code. Nextflow gets the software for each step in one of two ways, and you choose with `-profile`:

| | **conda** (the default) | **Singularity** (`-profile singularity`, or `-profile nemo` at the Crick) |
|---|---|---|
| What happens | The first run installs each tool, in the listed version, into `~/.barseq-nf/conda_envs` (about 10 minutes, once) | The first run downloads a ready-made container image with every tool already installed (once; nothing is installed) |
| You need | conda (step a) | Singularity or Apptainer, as on most HPCs |
| Works on | Mac, Linux, HPC | **Linux and HPC only**: Singularity doesn't run on a Mac, so on a Mac use conda |
| Same versions? | Yes: the same packages and versions as the image | Yes |

So on a Mac laptop nothing changes: run the commands as shown and conda installs the software. On a Linux computer with Singularity, add `-profile singularity` (e.g. `-profile test,singularity`). On NEMO, use `-profile nemo` ([section 5](#5-running-on-the-hpc-slurm)).

Nextflow itself is installed either way, separately (step b on a Mac, `ml Nextflow` on NEMO).

---

## 2. Running your own samples

Every time you open a new Terminal window, first run:

```bash
conda activate nextflow
```

### Step 1: make a samplesheet

The samplesheet is a spreadsheet with **one row per sample** and **four columns, in this order**:

| 1. sample name | 2. R1 file | 3. R2 file | 4. tag |
|---|---|---|---|
| STI9415A1_S63 | /Users/me/data/STI9415A1_S63_L003_R1_001.fastq.gz | /Users/me/data/STI9415A1_S63_L003_R2_001.fastq.gz | up |
| STI9415A19_S81 | /Users/me/data/STI9415A19_S81_L003_R1_001.fastq.gz | /Users/me/data/STI9415A19_S81_L003_R2_001.fastq.gz | down |

- **Column headings are optional.** Without headings, the columns **must be in the order above**. With a headings row, the columns can be in any order, as long as the headings say which is which:
  - sample name: `sample`;
  - R1 file: `fastq_1`, `R1` or `read1`;
  - R2 file: `fastq_2`, `R2` or `read2`;
  - tag: `tag`.

  Capitals don't matter. The pipeline treats the first row as headings when it contains no FASTQ file names.
- **sample name**: letters, numbers, `_`, `-` and `.` only (no spaces). Each name used once.
- **R1 / R2 file**: the full path to each `.fastq.gz` file is safest. (In Finder, right-click the file, hold **Option** and choose *Copy … as Pathname*.) A path relative to the folder the samplesheet is in also works.
- **tag**: `up` for UpTag samples or `down` for DownTag samples (`UpTag`, `DownTag` and `Dn` are fine too). The pipeline uses the right flanking sequences and barcode table for each.
- **dna_sample (optional, 5th column)**: the name of the DNA sample this library was made from. The UpTag and DownTag libraries of one DNA sample get the **same** name, e.g. `T600_rep1` for both. With this column, the pipeline also runs the [UpTag / DownTag checks](#uptag--downtag-checks). Without it (or with it left empty), everything else works as before. Each DNA sample can have at most one UpTag and one DownTag sample. With headings, call the column `dna_sample` (or `pair`).
- Make it in Excel and save it as **CSV** (*File > Save As > CSV UTF-8 (Comma delimited)*). A tab-separated text file also works. Blank rows are ignored.

If something in the samplesheet is wrong, the pipeline stops before doing anything and says which line and what to fix.

**Or let the helper write it for you.** Give it the folder with your FASTQ files and lists of which samples are UpTags and which are DownTags (one sample name per line):

```bash
python3 ~/pipelines/barseq-nf/tools/make_samplesheet.py \
    --fastq_dir /path/to/your/fastq/folder \
    --uptag_list uptag_samples.txt \
    --downtag_list downtag_samples.txt
```

If every sample has the same tag, use `--tag up` (or `--tag down`) instead of the two lists. To add the `dna_sample` column, also give `--dna_samples dna_samples.csv`, a CSV with the columns `sample,dna_sample`. Open `samplesheet.csv` to check it.

### Step 2: run the pipeline

Go to the folder where you want the results, then:

```bash
caffeinate -i nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv
```

(Using the GitHub copy instead? Write `jenjane118/barseq-nf` in place of `~/pipelines/barseq-nf/main.nf`, here and in every command below.)

**Why `caffeinate -i`?** A full run takes an hour or more, and if your Mac goes to sleep partway, the run stops. `caffeinate -i` (built into macOS) keeps the Mac awake until the command finishes, then lets it sleep normally. Keep the laptop plugged in. You can still close other windows and use the Mac as usual, but don't close the lid, as that sleeps the Mac anyway. Not needed on the HPC.

**How long it takes:** samples run in parallel, several at once. As a rough guide, 36 samples of 5–10 million read pairs take about 1–2 hours on a recent MacBook Pro, and about 30 minutes on the HPC, where all samples run at the same time. Afterwards, `results/pipeline_info/report.html` shows how long each step took.

If the run stops partway (your laptop sleeps, the Wi-Fi drops, there's an error), fix the problem and **run the same command with `-resume` on the end**. Finished steps are skipped.

```bash
caffeinate -i nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv -resume
```

### Step 3: your results

Everything is in `results/`:

| File | What it is |
|---|---|
| `multiqc_report.html` | **Open this first.** One report for the whole run: the FASTQ checks, what happened to every sample's reads, and fastp's quality and adapter plots |
| `counts_uptag.csv`, `counts_downtag.csv` | **The main results.** One row per barcode/gene, one column of counts per sample |
| `summary_read_counts.csv` | For each sample: **QC status**, read pairs, % merged, after dedup (only with `--dedup`), barcode found, matched to a gene, **% matched**, and notes on anything flagged |
| `00_fastq_qc/fastq_checks.csv` | The checks on the raw files (PASS / WARN / FAIL, and why) |
| `00_fastq_qc/fastp/` | fastp's report for each sample |
| `03_tag_qc/` | Only with a `dna_sample` column: the [UpTag / DownTag checks](#uptag--downtag-checks), including the summed counts and the flags |
| `02_barcount/uptag/`, `02_barcount/downtag/` | barcount.py's own output for each sample (count table, stats, and the reads that failed) |
| `logs/` | PEAR and seqkit reports for each sample |
| `pipeline_info/settings_used.yaml` | Every setting used in this run. Give it back to the pipeline to repeat the run exactly (see below) |
| `pipeline_info/report.html` | How long each step took and how much memory it used |

**Free up disk space after a run.** Nextflow keeps temporary files in a `work/` folder, which can be large. Once you're happy with the results, delete `work/`. You lose the ability to `-resume` that run, nothing else.

---

## 3. QC checks and flags

Every sample is given a **PASS**, **WARN** or **FAIL**:

| Result | Meaning | When |
|---|---|---|
| **FAIL** | Sample can't be used. **The pipeline stops** before processing anything and lists every failed sample with the reason | A file is corrupt or incomplete; a file has no reads; R1 and R2 have different numbers of reads; the read names in R1 and R2 don't match (not a real pair, or files from two samples); the same file is used twice in the samplesheet |
| **WARN** | Sample is processed, but have a look | **Raw files:** read length differs from most other samples; R1 and R2 have different lengths; far fewer reads than the other samples (less than 10% of the median); less than 80% of bases ≥ Q30. **Later steps:** less than 80% of read pairs merged; less than 70% of reads matched a gene (usually the wrong up/down tag, or the wrong flanking sequences) |
| **PASS** | All fine | |

**Where to see the flags**
- **In the Terminal**, at the end of the run: a list of every sample that needs checking and why. If nothing is listed, it says `All samples passed the QC checks.`
- **In `multiqc_report.html`**: the *FASTQ checks* and *Barcode counting summary* tables have a status column coloured green, orange or red.
- **In `summary_read_counts.csv`**: the `qc_status` and `qc_notes` columns.

If one sample fails, usually the fix is to download it again from the sequencing facility. To process the others in the meantime, add `--ignore_qc_failures`: failed samples are skipped and marked FAIL in the summary.

### Checking the QC before running everything (`--qc_only`)

For a new batch of data, especially from a facility you haven't used before, you can look at the QC first:

```bash
# 1. checks, fastp and MultiQC only
nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv --qc_only

# 2. open results/multiqc_report.html. If you are happy, run the rest:
caffeinate -i nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv -resume
```

The second command reuses the QC that's already done (that's what `-resume` does) and carries straight on to merging and counting. If the report shows a problem, fix the samplesheet or get the files re-sent first.

---

## UpTag / DownTag checks

Each DNA sample is amplified twice, once for the UpTag barcodes and once for the DownTag barcodes, in two separate PCRs. When the samplesheet says which UpTag and DownTag libraries come from the same DNA sample (the optional `dna_sample` column), the pipeline combines the two and runs three checks for every gene in every DNA sample:

| Flag | Meaning | Default |
|---|---|---|
| **Single-tag gene** (`tags_in_library`) | The gene has only an UpTag or only a DownTag barcode in the library. That's taken from the barcode tables: 97 genes are UpTag-only and 99 DownTag-only. Their summed counts come from one tag, and they can't be checked for discordance | listed, not excluded |
| **Low count** (`low_count`) | UpTag + DownTag reads (one tag for single-tag genes) below the threshold | `--low_count_threshold 20` |
| **Tag discordance** (`tag_discordant`) | The two tags disagree more than usual: one PCR may have failed for that gene in that sample, or one end of the deletion cassette may have changed. See below | `--discordance_threshold 3` |

**How discordance is measured.** For each gene, the pipeline takes its share of each tag's reads (reads ÷ that library's total), then computes log(UpTag share) − log(DownTag share). It adds half a read to each tag, so zeros don't give infinite values. Within each DNA sample, this log-ratio is turned into a robust z-score: subtract the sample's median and divide by its MAD (median absolute deviation, scaled like R's `mad()`). Doing this per DNA sample means a sample whose UpTag PCR simply worked better overall doesn't get every gene flagged. A cell is discordant if |z| is above the threshold. `z_unavailable` marks cells that can't be checked, mainly single-tag genes.

**Outputs, in `results/03_tag_qc/`:**

| File | What it is |
|---|---|
| `tag_qc_long.csv` | One row per gene × DNA sample: UpTag, DownTag and summed reads, log-ratio, z-score and all flags. The full record, including the values behind each flag |
| `counts_summed.csv` | **The table for further analysis.** One row per gene: `tags_in_library`; then UpTag + DownTag reads for each DNA sample (one column each, side by side); then `<sample>_low_count` and `<sample>_tag_discordant` (TRUE/FALSE) for each DNA sample. Nothing is removed: use the flag columns to exclude what you decide to |
| `single_tag_genes.csv` | Genes with only one tag in the library |
| `tag_qc_summary.csv` | Per DNA sample: how many cells were flagged, and the median and MAD of the log-ratio |
| `tag_discordance_z.png` | Histogram of all z-scores with the threshold marked. Check it to see whether the threshold suits your data. Made with conda; with `-profile singularity`/`nemo` the image has no matplotlib, so the histogram is skipped (everything else is made) |

The MultiQC report has an *UpTag / DownTag checks* section with the per-sample numbers and the histogram.

**Choosing the thresholds.** 20 reads and |z| > 3 are the values used in the lag-phase analysis these checks come from (`strain_lag_stage_classification.R`). For a new dataset, look at `tag_discordance_z.png` first. In that analysis, a sharp central peak was followed by smaller "shoulders" and a long tail. A threshold just outside the central peak flags both; a higher one flags only the extreme tail. Before deciding, it's worth plotting a few genes from the shoulder (UpTag and DownTag separately) to see whether they look like failures. The pipeline flags but never removes anything: what to exclude is up to you. The lag-phase analysis excluded low-count and discordant gene × sample cells. In R, for example:

```r
library(dplyr)
tab    <- readr::read_csv("results/03_tag_qc/counts_summed.csv")
dna    <- setdiff(names(tab), c("gene", "tags_in_library", grep("_low_count$|_tag_discordant$", names(tab), value = TRUE)))
counts <- as.matrix(tab[, dna]); rownames(counts) <- tab$gene                # genes x DNA samples
flagged <- as.matrix(tab[, paste0(dna, "_low_count")]) | as.matrix(tab[, paste0(dna, "_tag_discordant")])
counts_masked <- counts; counts_masked[flagged] <- NA                        # flagged cells set to NA
keep_genes <- rowSums(flagged) == 0                                          # or: genes never flagged in any sample
```

Single-tag genes are never flagged as discordant (they can't be checked). Use `tags_in_library` if you want to exclude them too.

These checks were checked against a direct R translation of the original script on the pilot samples: the flags were identical.

---

## 4. Changing the settings

### Where settings come from

There are three places, and each overrides the one before it:

| Where | What it's for | Who edits it |
|---|---|---|
| `nextflow.config` (in the pipeline folder) | The **defaults** for everyone using this copy of the pipeline | Nobody, for normal runs. Only the pipeline's maintainer, to change a default for the whole lab |
| **Your settings file** (a copy of `my_settings_template.yaml`, used with `-params-file`) | **Your choices for one experiment** | You. Keep it with the experiment |
| **The command line** (e.g. `--dedup`) | Quick one-off changes | You |

So **you only ever change one file**: your own settings file, or nothing at all if the defaults suit you. `my_settings_template.yaml` lists the same settings as `nextflow.config`, so you can see what can be changed. Any line you delete from your copy just falls back to the default. Every run records the settings it actually used in `results/pipeline_info/settings_used.yaml`.

### The easy way: a settings file

1. Copy `my_settings_template.yaml` from the pipeline folder into your experiment folder.
2. Open it in a text editor (TextEdit is fine) and change what you need. For example, to change the UpTag flanking sequences and allow no mismatches in the barcode:
   ```yaml
   input: 'samplesheet.csv'
   uptag_flank_left:  'CAAGCTAAGATATC'
   uptag_flank_right: 'TTTAAATGCGAAGTAA'
   max_distance_barcode: 0
   ```
3. Run with:
   ```bash
   nextflow run ~/pipelines/barseq-nf/main.nf -params-file my_settings.yaml
   ```

Before starting, the pipeline prints the flanks and mismatches it will use. It checks them too, so a typo in a sequence, or a mismatch number barcount.py can't use, stops the run with a message.

**To repeat a run exactly** (for a paper, or after updating the pipeline), use the settings file saved with its results:

```bash
nextflow run ~/pipelines/barseq-nf/main.nf -params-file results/pipeline_info/settings_used.yaml
```

### Or on the command line

Add any of these to the `nextflow run` command:

**Barcode matching**

| Option | Default | What it does |
|---|---|---|
| `--uptag_flank_left SEQ` | `CAAGCTAAGATATC` | Sequence just before the UpTag barcode |
| `--uptag_flank_right SEQ` | `TTTAAATGCGAAGTAA` | Sequence just after the UpTag barcode |
| `--downtag_flank_left SEQ` | `AGTGTCGAAAAGTATC` | Sequence just before the DownTag barcode |
| `--downtag_flank_right SEQ` | `TTTAAAATCCCCCCTA` | Sequence just after the DownTag barcode |
| `--max_distance_flanks N` | `1` | Mismatches allowed in the flanking sequences (0 or 1) |
| `--max_distance_barcode N` | `1` | Mismatches allowed in the barcode (0–3). More mismatches find more reads, but a read is more likely to be matched to the wrong gene |
| `--barcount_original` | off | Use the original barcount.py v0.92 instead of v0.93. Results are identical; v0.92 is about 3× slower (see notes at the end) |
| `--uptag_reference FILE` | bundled table | A different UpTag barcode table (`gene,barcode`) |
| `--downtag_reference FILE` | bundled table | A different DownTag barcode table |

**QC and trimming**

| Option | Default | What it does |
|---|---|---|
| `--skip_trimming` | off | Don't trim adapters. fastp still makes its QC report |
| `--adapter_r1 SEQ`, `--adapter_r2 SEQ` | auto-detect | Give the adapter sequences instead of letting fastp find them |
| `--qc_only` | off | Only run the checks, fastp and MultiQC, then stop (see section 3) |
| `--ignore_qc_failures` | off | Skip samples that fail the FASTQ checks instead of stopping |
| `--min_merge_rate N` | `80` | Flag a sample if fewer than N% of read pairs merge |
| `--min_percent_matched N` | `70` | Flag a sample if fewer than N% of reads match a gene |
| `--low_reads_fraction X` | `0.1` | Warn if a sample has fewer reads than this fraction of the run's median |
| `--min_q30 N` | `80` | Warn if fewer than N% of bases are ≥ Q30 |

fastp only trims adapters. Its quality, length and polyG filters are switched off, so no read is thrown away and the counts aren't changed in any other way. On the test sample, trimming removed adapter from 99% of reads, and the counts were exactly the same as without trimming: PEAR already removes adapter overhang when it merges. Trimming is on as a safeguard for libraries where that isn't true.

**Other**

| Option | Default | What it does |
|---|---|---|
| `--outdir NAME` | `results` | Folder for the results |
| `--dedup` | off | Remove duplicate reads with `seqkit rmdup -s`, as in the earlier manual workflow. Off by default: see [Why deduplication is off by default](#why-deduplication-is-off-by-default) |
| `--save_merged_reads` | off | Also keep the merged FASTQ from PEAR (large) |
| `--max_cpus N` | `4` | Most CPUs one step can use |

---

## Checking against an earlier analysis

To compare the pipeline's counts with an earlier analysis (one barcount `.csv` per sample, named `<sample>.csv`, e.g. from the old Snakemake workflow), run:

```bash
python3 ~/pipelines/barseq-nf/tools/compare_with_old.py --old_dir /path/to/old/barcount_out --results results
```

It compares every sample, UpTag and DownTag, and prints which samples are identical. For any that differ, it reports how many barcodes differ, by how much, and the correlation. The details go into `comparison_with_old.csv`.

To reproduce the earlier manual workflow exactly, run with **`--dedup --skip_trimming`**. If PEAR and seqkit are the same versions as before, the results should then be identical. With different tool versions, a few barcodes may differ by a count or two (correlation ≈ 0.999).

---

## Why deduplication is off by default

Each read carries two 4-base UMIs, one at each end, from the first PCR. In the earlier manual workflow, `seqkit rmdup -s` removed every read whose whole sequence (barcode and both UMIs) had been seen before, to remove PCR duplicates. The pilot comparison below showed that, in these libraries, this removes many **separate molecules** as well as duplicates, and that it affects abundant strains far more than the rest.

![Share of each barcode's reads kept by dedup, against abundance](assets/dedup_vs_abundance.png)

*Four pilot samples (STI9415A2, A10, A19, A30), counted with and without dedup. Each point is one barcode; lines are a fitted collision model.*

**What the comparison showed:**
- **Most barcodes lose about 4–6%** of their reads to dedup. These are genuine duplicates (sequencing and PCR), and they are removed evenly from all strains.
- **The most abundant barcodes lose 20–39%.** For example, SPAC20G8.02 in A30 has 69,198 reads without dedup but 42,130 with it.
- **The cause is chance UMI collisions.** With only two 4-base UMIs there are a limited number of UMI pairs (effectively 53,000–71,000 here, because the UMI bases are G-rich). When a strain has tens of thousands of molecules, many of them get the same UMI pair by chance, and dedup wrongly removes them as duplicates. A collision model (the lines) fits the observed losses to within about 0.5% of reads.
- **The effect on fitness comparisons is small for most strains, but large for abundant ones.** Between two samples, log2 ratios with and without dedup agree closely overall (correlation 0.999+, median difference 0.02 log2). But for the most abundant strains, dedup can change the answer: SPAC20G8.02 looks unchanged between A19 and A30 without dedup (−0.05 log2), but appears to fall by 23% with it (−0.37 log2).
- **Real duplication is low.** `check_umi_duplicates.py` on full-size samples found that only about 2–2.5% of reads are real duplicates, plus about 2% sequencing (neighbouring-cluster) duplicates.

**So by default the pipeline counts all reads.** This keeps a few percent of duplicate reads, spread evenly across strains, which adds a little noise but no abundance-dependent bias. Use **`--dedup`** to get the earlier behaviour, for example to compare with past analyses. A third option, collision-corrected counts (estimating the true number of molecules from the number of distinct UMI pairs), was considered. It gave answers close to the no-dedup counts, but was unstable for the most abundant strains, so it is not included.

**To check a new library type** (for example, different UMI lengths or PCR cycles), run the pipeline once with `--dedup` and once without, and compare. `estimate_umi_collisions.py` splits the reads that dedup would remove into chance UMI collisions and real duplicates, overall and by strain abundance, and draws a plot. Use a full-size sample: small samples have almost no collisions.

```bash
python3 ~/pipelines/barseq-nf/tools/estimate_umi_collisions.py results/01_merged_reads/*.assembled.fastq --out umi_check            # UpTag
python3 ~/pipelines/barseq-nf/tools/estimate_umi_collisions.py results/01_merged_reads/*.assembled.fastq --tag down --out umi_check_down
```

`check_umi_duplicates.py` answers a different question: do PCR copies keep both UMIs? (They do in our libraries, which is what the collision estimate assumes.)

(Merged reads are saved with `--save_merged_reads`.)

---

## 5. Running on the HPC (SLURM)

The same pipeline sends each step as a separate cluster job:

```bash
module load conda          # or however your HPC provides conda – check its documentation
conda activate nextflow
nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv -profile hpc --hpc_queue <partition> --hpc_account <account>
```

Leave out `--hpc_queue` / `--hpc_account` if your HPC doesn't need them. Run Nextflow itself inside `screen`/`tmux` or a small batch job so it keeps going after you log out. File paths in the samplesheet must be paths on the HPC.

**Without conda (Singularity).** If your HPC has Singularity/Apptainer, add `singularity` to the profile to use ready-made software images instead of conda (nothing is installed; the images are downloaded once):

```bash
nextflow run ~/pipelines/barseq-nf/main.nf --input samplesheet.csv -profile hpc,singularity --hpc_queue <partition>
```

Set `NXF_SINGULARITY_CACHEDIR` to a folder with space so the images are kept between runs.

**At the Crick (NEMO)** there is a ready-made profile, `nemo` (settings in `conf/nemo.config`: SLURM partition `ncpu` + Singularity):

```bash
ml Nextflow/26.04.6
ml Singularity
export NXF_SINGULARITY_CACHEDIR=/nemo/stp/<lab>/working/<you>/singularity_cache
nextflow run jenjane118/barseq-nf -profile test,nemo                          # quick test
nextflow run jenjane118/barseq-nf -profile nemo --input samplesheet.csv       # real run
```

---

## 6. Common problems

| Message | Fix |
|---|---|
| `nextflow: command not found` | Run `conda activate nextflow` first |
| `CondaError: Run 'conda init'` | Run `conda init zsh`, then close and reopen Terminal |
| `Cannot find file ... in samplesheet` | Check the path in the samplesheet. The safest kind is the full path (in Finder, right-click the file, hold **Option**, choose *Copy as Pathname*) |
| `The 'tag' column must be 'up' or 'down'` | Fix the tag for that sample |
| `N sample(s) to check` at the end of a run | Not an error. The run finished, but look at those samples in the MultiQC report before using their counts |
| `These samples failed the FASTQ checks` | Download those files again, or add `--ignore_qc_failures` to process the rest. The reasons are in `results/00_fastq_qc/fastq_checks.csv` |
| `Please fix these settings` | A flanking sequence has a non-DNA letter, or a mismatch number is out of range. The message says which |
| `Library not loaded: @rpath/...`, `Abort trap: 6` or `bad interpreter` | An old or broken copy of the software is being used. Delete the installed software (`rm -rf ~/.barseq-nf/conda_envs`, plus `.conda_envs` inside the pipeline folder if you have one from an older version) and run again with `-resume`. It reinstalls in about 10 minutes |
| `Conda environment file does not exist: .../environment.yml` | You have an old copy of the pipeline. Update it (`nextflow pull jenjane118/barseq-nf`) |
| `command not found` (e.g. `fastp`, `pear`) with `-profile singularity`/`nemo` | Singularity is not being used: check `singularity --version` works, and that the profile includes `singularity` or `nemo` |
| `Failed to create Conda environment` | Check your internet connection and run again. If it keeps failing, delete `~/.barseq-nf/conda_envs` and retry |
| Very low % matched for a sample | The sample probably has the wrong tag (up/down) in the samplesheet |

---

## How this pipeline was made: use of AI

This pipeline and its documentation were written with **Claude (Opus 5.5, Anthropic)**, an AI assistant, in November 2026, working with **Jennifer Stiens**.

- **Jennifer Stiens** designed the analysis, provided the original scripts and workflow (PEAR, seqkit, the Snakemake workflow), the test data and barcode tables, and decided what the pipeline should do: the QC checks, the settings, and whether to deduplicate. She ran the pipeline on her own computer and on real data, and compared it with her earlier analysis.
- **Claude** wrote the code: the Nextflow pipeline (`main.nf`, `nextflow.config`, `lib/`), the helper scripts in `bin/` and `tools/`, and the speed-up of barcount.py from v0.92 to v0.93. It also wrote this README, ran the tests described below, and analysed the deduplication and UMI questions.
- **barcount.py** was originally written by Stephan Kamrad in the [Bähler lab](https://github.com/Bahler-Lab/barcount). v0.93 changes only its speed and a Python 3 fix, not its results.

**How the code was checked:**
- The pipeline was tested on the bundled test sample, on deliberately broken input files, and on a range of samplesheet formats and settings.
- barcount v0.93 was compared with v0.92 file by file, giving identical output across all of its options.
- On 4 full-size pilot samples, the pipeline (with `--dedup --skip_trimming`) reproduced the earlier manual analysis exactly.
- The deduplication analysis is based on those pilot samples.

AI-written code can contain mistakes that tests don't catch. If you change the pipeline or use it on a new kind of library, check the results against an independent analysis, as was done here. When publishing results from this pipeline, describe its use of AI according to your journal's or institution's policy.

---

## What's in the pipeline folder

| | |
|---|---|
| `main.nf` | The pipeline: what each step does and in what order |
| `nextflow.config` | Default settings, software versions and computer resources |
| `my_settings_template.yaml` | Template for your own settings file (see section 4) |
| `tools/` | **Scripts you run yourself**: `make_samplesheet.py`, `compare_with_old.py`, `check_umi_duplicates.py`, `estimate_umi_collisions.py` |
| `bin/` | Scripts the **pipeline** runs inside its steps (barcount.py and helpers). Nextflow makes everything in `bin/` available to the steps automatically, so you don't run these by hand |
| `lib/` | Helper code for reading and checking the samplesheet and settings |
| `assets/` | Barcode tables, MultiQC settings and the figure in this README |
| `test_data/` | The small test sample used by `-profile test` |

---

## Notes on how this differs from the manual workflow

- **Deduplication is off by default.** The earlier manual workflow always removed duplicates. Use `--dedup` to do the same; see [Why deduplication is off by default](#why-deduplication-is-off-by-default).
- With `--dedup --skip_trimming`, results are identical to running PEAR → `seqkit rmdup -s` → barcount.py by hand. This was checked on 4 full-size pilot samples (2 UpTag, 2 DownTag). With adapter trimming on, a handful of barcodes per sample differ by a few reads (correlation 1.0).
- The bundled barcode tables have a header row (`Genes,UpTag barcodes`) that barcount.py was reading as a "gene". The pipeline removes it, and checks the tables for duplicates and non-DNA characters.
- **barcount.py v0.93.** The pipeline uses an updated barcount.py (v0.93) from the [Bähler lab](https://github.com/Bahler-Lab/barcount). It's about 3× faster than v0.92 and gives **byte-for-byte identical output**. This was checked on all output files, including the per-read debug file, across all of barcount's options (mismatches 0/1/2, `--rmdup`, read-length filters, UMIs, UpTag and DownTag settings, merged and unmerged reads). The changes:
  - the flanking sequences are first looked for as an exact match (the same search window as before), falling back to the original search otherwise;
  - counts are kept in a simple tally instead of updating the pandas table once per read;
  - barcode and `--rmdup` lookups use sets instead of lists;
  - the pure-Python fallback, used only if `python-Levenshtein` is missing, now works under Python 3.

  The original v0.92 is included unchanged as `bin/barcount_v0.92.py` and can be used with `--barcount_original`. Each sample's log (`02_barcount/*/<sample>.barcount.log`) starts with the version used, and `pipeline_info/settings_used.yaml` records the choice. Suggested methods wording: *"Barcodes were counted with barcount v0.93 (Bähler lab; github.com/Bahler-Lab/barcount)."*
