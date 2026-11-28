#!/usr/bin/env bash
# Check one sample's R1 and R2 files before anything else runs.
# Writes one line of results to <sample>.fastq_check.tsv; never stops the
# pipeline itself, so that every sample's problems can be reported together.
#
# usage: check_fastq.sh <sample> <tag> <R1> <R2>
set -uo pipefail
sample=$1; tag=$2; r1=$3; r2=$4
problems=()

# 1. are the files complete, readable gzip files?
for f in "$r1" "$r2"; do
    if [[ "$f" == *.gz ]] && ! gzip -t "$f" 2>/dev/null; then
        problems+=("$(basename "$f") is corrupt or incomplete (gzip check failed) - try downloading it again")
    fi
done

# 2. read counts and lengths
stats_ok=1
if (( ${#problems[@]} )); then
    stats_ok=0          # corrupt file: no point reading it
elif ! seqkit stats -T -a -j 2 "$r1" "$r2" > stats.tsv 2> stats.err; then
    problems+=("not a valid FASTQ file: $(grep -m1 -o 'ERRO.*' stats.err | sed 's/^ERRO[^ ]* //' | head -c 150)")
    stats_ok=0
fi

col() { awk -F'\t' -v row="$1" -v name="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==name) c=i} NR==row+1{print $c}' stats.tsv; }

if [[ $stats_ok == 1 ]]; then
    n1=$(col 1 num_seqs); n2=$(col 2 num_seqs)
    min1=$(col 1 min_len); avg1=$(col 1 avg_len); max1=$(col 1 max_len); q30_1=$(col 1 'Q30(%)')
    min2=$(col 2 min_len); avg2=$(col 2 avg_len); max2=$(col 2 max_len); q30_2=$(col 2 'Q30(%)')

    [[ "$n1" == 0 ]] && problems+=("R1 file has no reads")
    [[ "$n2" == 0 ]] && problems+=("R2 file has no reads")
    [[ "$n1" != "$n2" ]] && problems+=("R1 has $n1 reads but R2 has $n2 - the files do not match (incomplete download, or not a pair)")

    # 3. are R1 and R2 really a pair? the read names must match, in the same order
    if [[ "$n1" == "$n2" && "$n1" != 0 ]]; then
        id1=$(seqkit seq -n -i "$r1" | sed 's#/1$##' | cksum)
        id2=$(seqkit seq -n -i "$r2" | sed 's#/2$##' | cksum)
        [[ "$id1" != "$id2" ]] && problems+=("read names in R1 and R2 do not match - these may be files from different samples")
    fi
    [[ "$(basename "$r1")" == "$(basename "$r2")" ]] && problems+=("fastq_1 and fastq_2 are the same file")
else
    n1=NA; n2=NA; min1=NA; avg1=NA; max1=NA; q30_1=NA; min2=NA; avg2=NA; max2=NA; q30_2=NA
fi

if (( ${#problems[@]} )); then
    status=FAIL
    msg=$(printf '%s; ' "${problems[@]}"); msg=${msg%; }
else
    status=PASS; msg=""
fi

printf 'sample\ttag\tstatus\tr1_reads\tr2_reads\tr1_min_len\tr1_avg_len\tr1_max_len\tr2_min_len\tr2_avg_len\tr2_max_len\tr1_q30\tr2_q30\tproblems\n' > "${sample}.fastq_check.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample" "$tag" "$status" "$n1" "$n2" "$min1" "$avg1" "$max1" "$min2" "$avg2" "$max2" "$q30_1" "$q30_2" "$msg" \
    >> "${sample}.fastq_check.tsv"
