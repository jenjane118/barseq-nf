#!/usr/bin/env nextflow
/*
 * barseq-nf: count barcodes in bar-seq reads
 *
 *   QC   CHECK_FASTQ     R1 and R2 present, complete, a matching pair; read lengths
 *        QC_SUMMARY      compare samples; stop (or skip samples) if any FAIL
 *        FASTP           QC report, and trim Illumina adapters (skip with --skip_trimming)
 *   1.   PEAR_MERGE      merge paired-end reads (R1 + R2) into one read
 *   2.   SEQKIT_RMDUP    remove duplicate sequences: OFF by default, on with --dedup (see README)
 *   3.   PREP_REFERENCE  tidy the barcode tables
 *        BARCOUNT        find the barcode in each read and match it to a gene
 *   4.   MERGE_COUNTS    one count table per tag type: genes x samples
 *        SUMMARY         one table of read numbers for every sample
 *        TAG_QC          if the samplesheet pairs UpTag and DownTag samples (dna_sample column):
 *                        single-tag genes, low counts (UpTag + DownTag) and tag discordance
 *        MULTIQC         one HTML report for the whole run
 *
 * Run:  nextflow run main.nf --input samplesheet.csv
 */

include { samplesheetSeparator; parseSamplesheet; validateRow; checkSamplesheet; samplePairs; validateParams; paramsSummary; isOn; dedupOn } from './lib/helpers.nf'


process CHECK_FASTQ {
    tag "${meta.id}"
    label 'small'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    path "${meta.id}.fastq_check.tsv"

    script:
    """
    check_fastq.sh ${meta.id} ${meta.tag} ${read1} ${read2}
    """
}


process QC_SUMMARY {
    label 'small'
    publishDir "${params.outdir}/00_fastq_qc", mode: 'copy', pattern: 'fastq_checks.csv'

    input:
    path checks

    output:
    path "fastq_checks.csv",      emit: table
    path "fastq_checks_mqc.tsv",  emit: mqc
    path "passed_samples.txt",    emit: passed
    path "failed_samples.txt",    emit: failed
    path "samples_to_check.txt",  emit: to_check

    script:
    """
    qc_summary.py --low_reads_fraction ${params.low_reads_fraction} --min_q30 ${params.min_q30}
    """
}


process FASTP {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/00_fastq_qc/fastp", mode: 'copy', pattern: '*.{html,json}'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.id}_R1.trimmed.fastq.gz"), path("${meta.id}_R2.trimmed.fastq.gz"), emit: reads, optional: true
    path "${meta.id}.fastp.json", emit: json
    path "${meta.id}.fastp.html", emit: html

    script:
    // Only adapters are trimmed: quality, length and polyG filtering are switched off,
    // so no read is thrown away and the barcode counts are not changed by fastp.
    def adapters = params.adapter_r1 || params.adapter_r2
        ? [params.adapter_r1 ? "--adapter_sequence ${params.adapter_r1}" : '',
           params.adapter_r2 ? "--adapter_sequence_r2 ${params.adapter_r2}" : ''].join(' ')
        : '--detect_adapter_for_pe'
    def trimming = isOn(params.skip_trimming)
        ? '--disable_adapter_trimming'
        : "${adapters} -o ${meta.id}_R1.trimmed.fastq.gz -O ${meta.id}_R2.trimmed.fastq.gz"
    """
    fastp \\
        -i ${read1} -I ${read2} \\
        ${trimming} \\
        --disable_quality_filtering --disable_length_filtering --disable_trim_poly_g \\
        --thread ${task.cpus} \\
        --json ${meta.id}.fastp.json --html ${meta.id}.fastp.html \\
        --report_title "${meta.id}" \\
        ${params.fastp_extra_args ?: ''} \\
        2> ${meta.id}.fastp.log || { rc=\$?; echo "---- last lines of ${meta.id}.fastp.log ----" >&2; tail -n 40 ${meta.id}.fastp.log >&2; exit \$rc; }
    """
}


process PEAR_MERGE {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/01_merged_reads", mode: 'copy', enabled: params.save_merged_reads.toString().toLowerCase() in ['true', 'yes', '1', 'on'], pattern: '*.assembled.fastq'
    publishDir "${params.outdir}/logs/pear", mode: 'copy', pattern: '*.log'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.id}.assembled.fastq"), emit: assembled
    path "${meta.id}.pear.log", emit: log

    script:
    """
    pear -f ${read1} -r ${read2} -o ${meta.id} -j ${task.cpus} > ${meta.id}.pear.log 2>&1 || { rc=\$?; echo "---- last lines of ${meta.id}.pear.log ----" >&2; tail -n 40 ${meta.id}.pear.log >&2; exit \$rc; }
    # remove the reads PEAR could not merge, to save disk space
    rm -f ${meta.id}.unassembled.*.fastq ${meta.id}.discarded.fastq
    """
}


process SEQKIT_RMDUP {
    tag "${meta.id}"
    label 'small'
    publishDir "${params.outdir}/logs/dedup", mode: 'copy', pattern: '*.log'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.dedup.fastq"), emit: reads
    path "${meta.id}.dedup.log", emit: log

    script:
    """
    seqkit rmdup -s -o ${meta.id}.dedup.fastq ${reads} 2> ${meta.id}.dedup.log || { rc=\$?; echo "---- last lines of ${meta.id}.dedup.log ----" >&2; tail -n 40 ${meta.id}.dedup.log >&2; exit \$rc; }
    echo "reads_in \$(( \$(wc -l < ${reads}) / 4 ))" >> ${meta.id}.dedup.log
    echo "reads_out \$(( \$(wc -l < ${meta.id}.dedup.fastq) / 4 ))" >> ${meta.id}.dedup.log
    """
}


process PREP_REFERENCE {
    tag "${tag_type}tag"
    label 'small'

    input:
    tuple val(tag_type), path(reference), val(flank_left), val(flank_right)

    output:
    tuple val(tag_type), path("${tag_type}tag_reference.clean.csv"), val(flank_left), val(flank_right)

    script:
    """
    prep_reference.py ${reference} ${tag_type}tag_reference.clean.csv
    """
}


process BARCOUNT {
    tag "${meta.id}"
    label 'small'
    publishDir path: { "${params.outdir}/02_barcount/${meta.tag}tag" }, mode: 'copy'

    input:
    tuple val(meta), path(reads), path(reference), val(flank_left), val(flank_right)

    output:
    tuple val(meta), path("${meta.id}.csv"), emit: counts
    path "${meta.id}_stats.csv", emit: stats
    path "${meta.id}_{barcodes,noBarcode,unmatched}.fastq", emit: fastq
    path "${meta.id}.barcount.log", emit: log

    script:
    def barcount = isOn(params.barcount_original) ? 'barcount_v0.92.py' : 'barcount.py'
    """
    ${barcount} \\
        --fastq ${reads} \\
        --flanking_left ${flank_left} \\
        --flanking_right ${flank_right} \\
        --max_distance_flanks ${params.max_distance_flanks} \\
        --max_distance_barcode ${params.max_distance_barcode} \\
        --barcode_table ${reference} \\
        --out ${meta.id} \\
        --save_extracted_barcodes \\
        --verbose > ${meta.id}.barcount.log 2>&1 || { rc=\$?; echo "---- last lines of ${meta.id}.barcount.log ----" >&2; tail -n 40 ${meta.id}.barcount.log >&2; exit \$rc; }
    """
}


process MERGE_COUNTS {
    tag "${tag_type}tag"
    label 'small'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(tag_type), val(sample_ids), path(count_files)

    output:
    path "counts_${tag_type}tag.csv"

    script:
    """
    merge_counts.py --out counts_${tag_type}tag.csv --samples ${sample_ids.join(' ')} --files ${count_files.join(' ')}
    """
}


process SUMMARY {
    label 'small'
    publishDir "${params.outdir}", mode: 'copy', pattern: '*.csv'

    input:
    path fastq_checks
    path logs

    output:
    path "summary_read_counts.csv", emit: table
    path "*_mqc.tsv",               emit: mqc
    path "samples_to_check.txt",    emit: to_check

    script:
    """
    summarise_run.py --out summary_read_counts.csv \\
        --fastq_checks ${fastq_checks} \\
        --min_merge_rate ${params.min_merge_rate} --min_percent_matched ${params.min_percent_matched}
    """
}


process TAG_QC {
    label 'small'
    publishDir "${params.outdir}/03_tag_qc", mode: 'copy', pattern: '{*.csv,tag_discordance_z.png}'

    input:
    path pairs
    path counts
    path references

    output:
    path "*.csv", emit: tables
    path "tag_discordance_z.png", emit: plot, optional: true
    path "*_mqc.*", emit: mqc

    script:
    """
    UP=""; DOWN=""
    [ -f counts_uptag.csv ]   && UP="--uptag_counts counts_uptag.csv"
    [ -f counts_downtag.csv ] && DOWN="--downtag_counts counts_downtag.csv"
    tag_qc.py --pairs ${pairs} \$UP \$DOWN \\
        --uptag_reference uptag_reference.clean.csv --downtag_reference downtag_reference.clean.csv \\
        --low_count ${params.low_count_threshold} --discordance ${params.discordance_threshold}
    [ -f tag_discordance_z.png ] && cp tag_discordance_z.png tag_discordance_z_mqc.png || true
    """
}


process MULTIQC {
    label 'small'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path files
    path config

    output:
    path "multiqc_report.html"
    path "multiqc_report_data"

    script:
    """
    multiqc . --config ${config} --filename multiqc_report.html --force
    """
}


workflow {
    main:
    validateParams(params)
    log.info paramsSummary(params)

    // ---- read and check the samplesheet ----------------------------------
    ch_samplesheet = channel.fromPath(params.input, checkIfExists: true)

    // headings are optional: see parseSamplesheet() in lib/helpers.nf
    ch_rows = ch_samplesheet
        .splitCsv(header: false, sep: samplesheetSeparator(params.input))
        .toList()
        .map { rows -> parseSamplesheet(rows, params.input) }

    ch_samples = ch_rows
        .map { rows -> rows.collect { row -> validateRow(row, params.input) } }
        .map { rows -> checkSamplesheet(rows, params.input) }
        .flatMap()

    // optional dna_sample column: which UpTag and DownTag samples share a DNA sample
    ch_pairs_file = ch_rows
        .map { rows -> samplePairs(rows, params.input) }     // checks run here, so errors show clearly
        .flatMap()
        .collectFile(name: 'sample_pairs.csv', newLine: true, seed: 'sample,tag,dna_sample', sort: false)

    // ---- QC: check every FASTQ pair, then decide which samples continue --
    CHECK_FASTQ(ch_samples)
    QC_SUMMARY(CHECK_FASTQ.out.collect())

    ch_passed_ids = QC_SUMMARY.out.failed
        .map { f ->
            def failed = f.readLines().findAll { line -> line.trim() }
            if (failed && !isOn(params.ignore_qc_failures)) {
                error("These samples failed the FASTQ checks:\n  " + failed.join("\n  ") +
                      "\n\nFix or remove them from the samplesheet and run again, or add --ignore_qc_failures" +
                      " to skip them and process the rest. Details: ${params.outdir}/00_fastq_qc/fastq_checks.csv")
            }
            if (failed) {
                log.warn("Skipping ${failed.size()} sample(s) that failed the FASTQ checks:")
                failed.each { line -> log.warn("  SKIPPED  ${line}") }
            }
            return true
        }
        .combine(QC_SUMMARY.out.passed)
        .map { _ok, f -> [f.readLines().collect { line -> line.trim() }] }

    ch_qc_passed = ch_samples
        .combine(ch_passed_ids)
        .filter { meta, _r1, _r2, ids -> meta.id in ids }
        .map { meta, r1, r2, _ids -> [meta, r1, r2] }

    // ---- fastp: QC report, and adapter trimming ---------------------------
    FASTP(ch_qc_passed)
    def ch_for_merge = isOn(params.skip_trimming) ? ch_qc_passed : FASTP.out.reads

    def ch_multiqc_files = FASTP.out.json.mix(QC_SUMMARY.out.mqc)
    def ch_to_check = QC_SUMMARY.out.to_check

    if (!isOn(params.qc_only)) {
        // ---- barcode settings for each tag type ------------------------------
        ch_refs = channel.of(
            ['up',   file(params.uptag_reference,   checkIfExists: true), params.uptag_flank_left.toUpperCase(),   params.uptag_flank_right.toUpperCase()],
            ['down', file(params.downtag_reference, checkIfExists: true), params.downtag_flank_left.toUpperCase(), params.downtag_flank_right.toUpperCase()]
        )
        PREP_REFERENCE(ch_refs)

        // ---- 1. merge, 2. deduplicate ----------------------------------------
        PEAR_MERGE(ch_for_merge)

        def ch_reads = PEAR_MERGE.out.assembled
        def ch_dedup_logs = channel.empty()
        if (dedupOn(params)) {
            SEQKIT_RMDUP(PEAR_MERGE.out.assembled)
            ch_reads = SEQKIT_RMDUP.out.reads
            ch_dedup_logs = SEQKIT_RMDUP.out.log
        }

        // ---- 3. count barcodes, using the settings that match each sample's tag
        ch_to_count = ch_reads
            .map { meta, reads -> [meta.tag, meta, reads] }
            .combine(PREP_REFERENCE.out, by: 0)
            .map { _tag_type, meta, reads, ref, fl, fr -> [meta, reads, ref, fl, fr] }
        BARCOUNT(ch_to_count)

        // ---- 4. combine into one table per tag type --------------------------
        ch_by_tag = BARCOUNT.out.counts
            .map { meta, f -> [meta.tag, meta.id, f] }
            .groupTuple()
        MERGE_COUNTS(ch_by_tag)

        // ---- read-count summary and MultiQC report ---------------------------
        ch_all_logs = PEAR_MERGE.out.log
            .mix(ch_dedup_logs, BARCOUNT.out.stats)
            .collect()
        SUMMARY(QC_SUMMARY.out.table, ch_all_logs)

        ch_multiqc_files = ch_multiqc_files.mix(SUMMARY.out.mqc.flatten())

        // ---- UpTag / DownTag checks, if the samplesheet pairs the samples -
        if (isOn(params.tag_qc)) {
            TAG_QC(
                ch_pairs_file,
                MERGE_COUNTS.out.collect(),
                PREP_REFERENCE.out.map { _t, ref, _fl, _fr -> ref }.collect()
            )
            ch_multiqc_files = ch_multiqc_files.mix(TAG_QC.out.mqc.flatten())
        }
        ch_to_check = SUMMARY.out.to_check
    }

    MULTIQC(ch_multiqc_files.collect(), file("${projectDir}/assets/multiqc_config.yml"))

    // ---- list the samples to look at, at the end of the run ---------------
    ch_to_check.subscribe { f ->
        def lines = f.readLines().findAll { line -> line.trim() }.sort { line -> line.startsWith('FAIL') ? 0 : 1 }
        if (lines) {
            log.warn("${lines.size()} sample(s) to check - details in multiqc_report.html and summary_read_counts.csv:")
            lines.each { line -> log.warn("  ${line}") }
        }
    }

    // ---- record the settings used, so the run can be repeated ------------
    def info_dir = file("${params.outdir}/pipeline_info")
    info_dir.mkdirs()
    info_dir.resolve('settings_used.yaml').text = paramsSummary(params, true)

    onComplete:
    // QC result, read from the published tables, so it is always shown at the end
    def qcTable = isOn(params.qc_only) ? file("${params.outdir}/00_fastq_qc/fastq_checks.csv")
                                        : file("${params.outdir}/summary_read_counts.csv")
    if (workflow.success && qcTable.exists()) {
        def qcRows = qcTable.readLines().drop(1).findAll { line -> line.trim() }
        def statusCol = qcTable.readLines()[0].split(',').toList().indexOf(isOn(params.qc_only) ? 'status' : 'qc_status')
        def flagged = qcRows.findAll { line -> line.split(',', -1)[statusCol] != 'PASS' }
        if (flagged) {
            log.warn("QC: ${flagged.size()} of ${qcRows.size()} sample(s) flagged - see the list above, " +
                     "multiqc_report.html and ${qcTable.name}")
        } else {
            log.info("\nQC: all ${qcRows.size()} sample(s) passed the QC checks.")
        }
    }
    if (workflow.success && isOn(params.qc_only)) {
        log.info "\nQC finished. Look at ${file(params.outdir).toAbsolutePath()}/multiqc_report.html" +
                 "\nIf you are happy, run the same command again WITHOUT --qc_only and WITH -resume.\n"
    } else if (workflow.success) {
        log.info "\nDone! Your results are in: ${file(params.outdir).toAbsolutePath()}" +
                 "\nStart with multiqc_report.html and summary_read_counts.csv\n"
    } else {
        log.info "\nThe pipeline stopped with an error. Read the message above; the README lists common problems.\n"
    }
}
