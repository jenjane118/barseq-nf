/*
 * The samplesheet can be comma-separated (CSV) or tab-separated, with or
 * without column headings. This works out which, from the first line.
 */
def samplesheetSeparator(samplesheet) {
    def first = file(samplesheet).readLines().find { line -> line.trim() } ?: ''
    if (first.contains('\t') && !first.contains(',')) {
        return '\t'
    }
    if (first.contains(';') && !first.contains(',')) {
        error "The samplesheet '${samplesheet}' uses ; between columns. In Excel, choose File > Save As > " +
              "'CSV UTF-8 (Comma delimited)', or use commas between the columns"
    }
    return ','
}

/*
 * Turn the rows of the samplesheet (lists of cells) into one map per sample:
 * [sample, fastq_1, fastq_2, tag].
 *
 *   - Without headings, the columns must be in this order:
 *         sample name, R1 file, R2 file, tag (up or down)
 *   - With headings, the columns can be in any order; common names are understood.
 *
 * The first row counts as headings if none of its cells is a FASTQ file.
 */
def parseSamplesheet(rows, samplesheet) {
    def names = [
        sample : ['sample', 'sample_name', 'samplename', 'sample_id', 'name', 'id'],
        fastq_1: ['fastq_1', 'fastq1', 'r1', 'read1', 'read_1', 'reads1', 'forward', 'fastq_r1', 'file1', 'file_1'],
        fastq_2: ['fastq_2', 'fastq2', 'r2', 'read2', 'read_2', 'reads2', 'reverse', 'fastq_r2', 'file2', 'file_2'],
        tag    : ['tag', 'tags', 'tag_type', 'tagtype', 'type', 'barcode', 'uptag_downtag', 'up_down'],
    ]
    // optional: which UpTag and DownTag samples come from the same DNA sample
    def optionalNames = [
        dna_sample: ['dna_sample', 'dna', 'dna_id', 'dna_sample_id', 'pair', 'pair_id', 'biological_sample', 'sample_pair'],
    ]

    // tidy the cells: remove spaces, a hidden byte-order mark, empty rows and trailing empty columns
    def clean = []
    rows.eachWithIndex { row, i ->
        def cells = row.collect { c -> (c ?: '').toString().replace('\uFEFF', '').trim() }
        def lastFilled = cells.findLastIndexOf { c -> c }
        cells = lastFilled >= 0 ? cells[0..lastFilled] : []
        if (cells) {
            clean << [line: i + 1, cells: cells]
        }
    }
    if (!clean) {
        error "No samples found in '${samplesheet}'"
    }

    def first = clean[0].cells
    def hasHeadings = !first.any { c -> looksLikeFastq(c) || findFile(c, samplesheet).exists() }
    def columns = [sample: 0, fastq_1: 1, fastq_2: 2, tag: 3]

    if (hasHeadings) {
        def found = [:]
        first.eachWithIndex { heading, i ->
            def h = heading.toLowerCase().replaceAll(/[\s-]+/, '_')
            (names + optionalNames).each { key, options ->
                if (h in options && !found.containsKey(key)) {
                    found[key] = i
                }
            }
        }
        def missing = names.keySet().findAll { key -> !found.containsKey(key) }
        if (missing) {
            error "The first row of '${samplesheet}' looks like column headings (${first.join(', ')}), " +
                  "but I can't tell which column holds: ${missing.join(', ')}.\n" +
                  "  Either use the headings  sample, fastq_1, fastq_2, tag  (any order),\n" +
                  "  or delete the headings row and put the columns in this order: sample name, R1 file, R2 file, tag (up/down)"
        }
        columns = found
        clean = clean.drop(1)
        if (!clean) {
            error "'${samplesheet}' has a headings row but no samples under it"
        }
    }

    if (!hasHeadings) {
        columns.dna_sample = 4      // optional 5th column, without headings
    }
    def required = ['sample', 'fastq_1', 'fastq_2', 'tag']
    def width = required.collect { k -> columns[k] }.max() + 1
    return clean.collect { r ->
        if (r.cells.size() < width) {
            def expected = hasHeadings ? "the columns named in the headings row" :
                           "4 columns, in this order: sample name, R1 file, R2 file, tag (up/down)"
            error "Line ${r.line} of '${samplesheet}' has only ${r.cells.size()} column(s) " +
                  "(${r.cells.join(', ')}). Each row needs ${expected}"
        }
        [sample : r.cells[columns.sample],
         fastq_1: r.cells[columns.fastq_1],
         fastq_2: r.cells[columns.fastq_2],
         tag    : r.cells[columns.tag],
         dna_sample: columns.containsKey('dna_sample') && r.cells.size() > columns.dna_sample ? r.cells[columns.dna_sample] : '',
         line   : r.line]
    }
}

def looksLikeFastq(cell) {
    return cell ==~ /(?i).*\.(fastq|fq)(\.gz)?$/
}

/*
 * Check one sample and turn it into [meta, read1, read2].
 * Gives a plain-English error if something is wrong.
 */
def validateRow(row, samplesheet) {
    def where = "on line ${row.line} of '${samplesheet}' (sample '${row.sample}')"

    ['sample', 'fastq_1', 'fastq_2', 'tag'].each { col ->
        if (!row[col]) {
            error "Empty '${col}' ${where}"
        }
    }

    def tag = row.tag.toLowerCase().replace('tag', '').replace('_', '').replace(' ', '')
    if (!(tag in ['up', 'down', 'dn'])) {
        error "The tag must be 'up' or 'down' (found '${row.tag}') ${where}. " +
              "Without headings, the columns must be in this order: sample name, R1 file, R2 file, tag"
    }
    tag = tag == 'dn' ? 'down' : tag
    if (!(row.sample ==~ /[A-Za-z0-9_.-]+/)) {
        error "Sample names can only contain letters, numbers, _ - and . (found '${row.sample}' on line ${row.line})"
    }

    def r1 = findFile(row.fastq_1, samplesheet)
    def r2 = findFile(row.fastq_2, samplesheet)
    if (!r1.exists()) { error "Cannot find the R1 file '${row.fastq_1}' ${where}" }
    if (!r2.exists()) { error "Cannot find the R2 file '${row.fastq_2}' ${where}" }

    return [[id: row.sample, tag: tag], r1, r2]
}

/*
 * A file path in the samplesheet can be absolute, relative to the folder you
 * run the pipeline from, or relative to the folder the samplesheet is in.
 */
def findFile(path, samplesheet) {
    def f = file(path)
    if (!f.exists()) {
        def beside = file(samplesheet).toAbsolutePath().parent.resolve(path)
        if (beside.exists()) {
            f = beside
        }
    }
    return f
}

/*
 * Checks across the whole samplesheet: every sample name used once, and no
 * FASTQ file listed twice.
 */
def checkSamplesheet(rows, samplesheet) {
    def problems = []
    def names = rows.collect { r -> r[0].id }
    names.unique(false).each { n ->
        if (names.count(n) > 1) { problems << "sample name '${n}' is used ${names.count(n)} times" }
    }
    def files = rows.collectMany { r -> [r[1].toString(), r[2].toString()] }
    files.unique(false).each { f ->
        if (files.count(f) > 1) { problems << "file '${f}' is listed more than once" }
    }
    if (problems) {
        error "Problems in samplesheet '${samplesheet}':\n  " + problems.join("\n  ")
    }
    return rows
}

/*
 * Check the settings before anything runs, with plain-English messages.
 */
def validateParams(p) {
    def problems = []
    if (!p.input) {
        problems << "Please give a samplesheet, for example:  --input samplesheet.csv"
    }
    ['uptag_flank_left', 'uptag_flank_right', 'downtag_flank_left', 'downtag_flank_right'].each { k ->
        def v = p[k]
        if (!(v instanceof String) || !(v ==~ /(?i)[ACGTN]+/)) {
            problems << "--${k} must be a DNA sequence (A, C, G, T, N); got '${v}'"
        } else if (v.size() < 6) {
            problems << "--${k} is only ${v.size()} bases; flanking sequences that short will match by chance"
        }
    }
    if (!(p.max_distance_flanks.toString() in ['0', '1'])) {
        problems << "--max_distance_flanks must be 0 or 1 (barcount.py allows no more); got '${p.max_distance_flanks}'"
    }
    if (!(p.max_distance_barcode.toString() ==~ /\d+/)) {
        problems << "--max_distance_barcode must be a whole number (0, 1, 2 ...); got '${p.max_distance_barcode}'"
    } else if ((p.max_distance_barcode as int) > 3) {
        problems << "--max_distance_barcode ${p.max_distance_barcode} is very high: barcodes would match the wrong gene. Use 3 or less"
    }
    ['low_count_threshold', 'discordance_threshold'].each { k ->
        if (!(p[k].toString() ==~ /\d+(\.\d+)?/)) {
            problems << "--${k} must be a number (0 or more); got '${p[k]}'"
        }
    }
    ['min_merge_rate', 'min_percent_matched', 'min_q30'].each { k ->
        if (!(p[k].toString() ==~ /\d+(\.\d+)?/) || (p[k] as double) > 100) {
            problems << "--${k} must be a percentage between 0 and 100; got '${p[k]}'"
        }
    }
    ['adapter_r1', 'adapter_r2'].each { k ->
        if (p[k] && !(p[k].toString() ==~ /(?i)[ACGTN]+/)) {
            problems << "--${k} must be a DNA sequence; got '${p[k]}'"
        }
    }
    if (problems) {
        error "Please fix these settings:\n  " + problems.join("\n  ")
    }
}

/*
 * The settings that affect the results. As text for the screen, or as YAML
 * that can be given back to the pipeline with -params-file to repeat a run.
 */
def paramsSummary(p, asYaml = false) {
    def keys = ['input', 'outdir', 'skip_trimming', 'adapter_r1', 'adapter_r2', 'fastp_extra_args',
                'dedup', 'ignore_qc_failures', 'low_reads_fraction', 'min_q30',
                'min_merge_rate', 'min_percent_matched',
                'uptag_flank_left', 'uptag_flank_right', 'uptag_reference',
                'downtag_flank_left', 'downtag_flank_right', 'downtag_reference',
                'max_distance_flanks', 'max_distance_barcode', 'barcount_original',
                'tag_qc', 'low_count_threshold', 'discordance_threshold']
    if (asYaml) {
        def lines = keys.collect { k ->
            def v = p[k]
            def onOff = ['skip_trimming', 'ignore_qc_failures', 'barcount_original', 'tag_qc']
            def shown = k == 'dedup' ? dedupOn(p) :
                        k in onOff ? isOn(v) :
                        v == null ? (k == 'fastp_extra_args' ? "''" : 'null') :
                        (v instanceof String ? "'${v}'" : v)
            "${k}: ${shown}"
        }
        return "# Settings used for this run (${new Date()})\n" +
               "# To repeat it:  nextflow run main.nf -params-file settings_used.yaml\n" +
               lines.join("\n") + "\n"
    }
    def lines = [
        "UpTag   flanks : ${p.uptag_flank_left} ... ${p.uptag_flank_right}",
        "DownTag flanks : ${p.downtag_flank_left} ... ${p.downtag_flank_right}",
        "Mismatches     : flanks ${p.max_distance_flanks}, barcode ${p.max_distance_barcode}",
        "Adapter trim   : ${isOn(p.skip_trimming) ? 'off' : (p.adapter_r1 || p.adapter_r2 ? 'on (adapters given)' : 'on (auto-detect)')}",
        "Deduplication  : ${dedupOn(p) ? 'on (--dedup)' : 'off (default)'}",
        "barcount       : ${isOn(p.barcount_original) ? 'v0.92 (original)' : 'v0.93'}",
        "Tag QC         : ${isOn(p.tag_qc) ? "low count < ${p.low_count_threshold} reads, discordance |z| > ${p.discordance_threshold} (needs dna_sample column)" : 'off'}",
    ]
    return "\nbarseq-nf settings\n------------------\n" + lines.join("\n") + "\n"
}

/*
 * On/off settings arrive from the command line as text ("true", "false"), and
 * any text counts as true. This reads them properly: true, yes, 1 and on are ON.
 */
def isOn(value) {
    if (value instanceof Boolean) {
        return value
    }
    return value != null && value.toString().trim().toLowerCase() in ['true', 'yes', '1', 'on']
}

/*
 * Is deduplication switched on? It is off by default (see README: chance UMI
 * collisions make dedup undercount abundant barcodes). --dedup switches it on.
 * The old setting skip_dedup is still understood, so a settings file saved by an
 * earlier version (skip_dedup: false) repeats that run exactly, with dedup on.
 */
def dedupOn(p) {
    if (isOn(p.dedup)) {
        return true
    }
    if (p.skip_dedup != null && p.skip_dedup.toString().trim() != '') {
        return !isOn(p.skip_dedup)
    }
    return false
}

/*
 * Optional: which UpTag and DownTag samples come from the same DNA sample
 * (samplesheet column dna_sample). Each DNA sample may have at most one UpTag
 * and one DownTag sample. Returns lines "sample,tag,dna_sample" for the samples
 * that have one; an empty list if the column isn't used.
 */
def samplePairs(rows, samplesheet) {
    def withDna = rows.findAll { r -> r.dna_sample }
    def problems = []
    withDna.groupBy { r -> r.dna_sample }.each { dna, rs ->
        def tags = rs.collect { r -> normaliseTag(r.tag) }
        if (tags.count('up') > 1 || tags.count('down') > 1) {
            problems << "DNA sample '${dna}' has ${tags.count('up')} UpTag and ${tags.count('down')} DownTag samples " +
                        "(${rs.collect { r -> r.sample }.join(', ')}): it should have at most one of each"
        }
        if (!(dna ==~ /[A-Za-z0-9_.-]+/)) {
            problems << "dna_sample names can only contain letters, numbers, _ - and . (found '${dna}')"
        }
    }
    if (problems) {
        error "Problems in the dna_sample column of '${samplesheet}':\n  " + problems.join("\n  ")
    }
    return withDna.collect { r -> "${r.sample},${normaliseTag(r.tag)},${r.dna_sample}" }
}

def normaliseTag(tag) {
    def t = tag.toLowerCase().replace('tag', '').replace('_', '').replace(' ', '')
    return t == 'dn' ? 'down' : t
}
