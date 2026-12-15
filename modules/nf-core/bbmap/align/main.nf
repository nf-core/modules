// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq: List<Path>,
        ref: Path,
        output_format: String?,
        output_reads: String?,
        interleaved_output: Boolean,
        reports: List<String>,
        bbmap_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: out_bam ? file(out_bam[0]) : null,
        reads: out_reads ? (out_reads.size() == 2 ? [file(out_reads[0]), file(out_reads[1])] : [file(out_reads[0])]) : null,
        index: built_index ? file('ref', type: 'dir') : null,
        log: file("${prefix}.bbmap.log"),
        stats: file("${prefix}.stats.txt", optional: true),
        scafstats: file("${prefix}.scafstats.txt", optional: true),
        covstats: file("${prefix}.covstats.txt", optional: true),
        rpkm: file("${prefix}.rpkm.txt", optional: true),
        covhist: file("${prefix}.covhist.txt", optional: true),
        basecov: file("${prefix}.basecov.txt", optional: true),
        bincov: file("${prefix}.bincov.txt", optional: true),
        bhist: file("${prefix}.bhist.txt", optional: true),
        qhist: file("${prefix}.qhist.txt", optional: true),
        aqhist: file("${prefix}.aqhist.txt", optional: true),
        bqhist: file("${prefix}.bqhist.txt", optional: true),
        lhist: file("${prefix}.lhist.txt", optional: true),
        ihist: file("${prefix}.ihist.txt", optional: true),
        ehist: file("${prefix}.ehist.txt", optional: true),
        qahist: file("${prefix}.qahist.txt", optional: true),
        indelhist: file("${prefix}.indelhist.txt", optional: true),
        mhist: file("${prefix}.mhist.txt", optional: true),
        gchist: file("${prefix}.gchist.txt", optional: true),
        idhist: file("${prefix}.idhist.txt", optional: true),
        bamscript: file("${prefix}.bamscript.sh", optional: true),
    )

    script:
    def args = bbmap_align_args ?: ''
    prefix = output_prefix ?: id
    outputs = bbmapAlignOutputs(single_end, prefix, output_format, output_reads, interleaved_output)
    def report_files = bbmapAlignReports(prefix, reports)
    def report_names = report_files.collect { pair -> pair[1] }.toList()
    out_bam = outputs.files.findAll { file_name -> file_name.endsWith('.bam') }.toList()
    out_reads = outputs.files.findAll { file_name -> file_name !in out_bam }.toList()
    // Only a fasta reference makes bbmap write the index; a staged index named 'ref' must not be re-emitted
    built_index = ref.isDirectory() ? [] : ['ref']

    def fastq_files = fastq
    def input = fastq_files.size() == 2
        ? "in=\"${fastq_files[0].name}\" in2=\"${fastq_files[1].name}\""
        : single_end ? "in=\"${fastq_files[0].name}\"" : "in=\"${fastq_files[0].name}\" interleaved=t"
    def report_args = report_files.collect { pair -> "${pair[0]}=\"${pair[1]}\"" }.join(' ')
    def output = outputs.files.size() == 2
        ? "${outputs.key}=\"${outputs.files[0]}\" ${outputs.key}2=\"${outputs.files[1]}\""
        : "${outputs.key}=\"${outputs.files[0]}\""
    // An output named like a staged input makes bbmap fail, or clobbers the input with overwrite=t
    def input_names = fastq_files.collect { f -> f.name }.toList() + [ref.name]
    if ((outputs.files + report_names + built_index).any { file_name -> file_name in input_names }) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    // bbmap can exit 0 without writing an output; only uncompressed fastq/fasta and the reports may be empty
    def check_outputs = (outputs.files + report_names)
        .collect { file_name ->
            def test_flag = file_name.endsWith('.bam') || file_name.endsWith('.gz') ? '-s' : '-e'
            "test ${test_flag} \"${file_name}\" || { echo 'ERROR: bbmap did not write ${file_name}' >&2; exit 1; }"
        }
        .join('\n    ')

    // A directory named 'ref' is found by bbmap on its own; any other directory must contain 'ref'
    def db = ''
    if (ref.isDirectory()) {
        if (ref.name != 'ref') {
            db = "path=\"${ref.name}\""
        }
    }
    else {
        db = "ref=\"${ref.name}\""
    }

    """
    bbmap.sh \\
        ${db} \\
        ${input} \\
        ${output} \\
        ${report_args} \\
        ${args} \\
        threads=${task.cpus} \\
        -Xmx${task.memory.toGiga()}g \\
        >| "${prefix}.bbmap.log" 2>&1

    ${check_outputs}
    """

    stub:
    prefix = output_prefix ?: id
    outputs = bbmapAlignOutputs(single_end, prefix, output_format, output_reads, interleaved_output)
    def report_files = bbmapAlignReports(prefix, reports)
    out_bam = outputs.files.findAll { file_name -> file_name.endsWith('.bam') }.toList()
    out_reads = outputs.files.findAll { file_name -> file_name !in out_bam }.toList()
    built_index = ref.isDirectory() ? [] : ['ref']
    def create_outputs = outputs.files
        .collect { file_name ->
            file_name.endsWith('.gz') ? "echo '' | gzip > \"${file_name}\"" : "touch \"${file_name}\""
        }
        .join('\n    ')
    def touch_reports = report_files.collect { pair -> "touch \"${pair[1]}\"" }.join('\n    ')
    // Keep in sync with the bbmap/index stub
    def create_index = built_index
        ? [
            'mkdir -p ref/genome/1 ref/index/1',
            'echo "" | gzip > ref/genome/1/chr1.chrom.gz',
            'echo "" | gzip > ref/genome/1/scaffolds.txt.gz',
            'touch ref/genome/1/info.txt ref/genome/1/summary.txt ref/index/1/chr1_index_k13_c15_b1.block',
            'echo "" | gzip > ref/index/1/chr1_index_k13_c15_b1.block2.gz',
        ].join('\n    ')
        : ''
    """
    ${create_outputs}
    ${touch_reports}
    ${create_index}
    touch "${prefix}.bbmap.log"
    """
}

// Shared by script and stub so both validate and name outputs identically
def bbmapAlignOutputs(single_end: Boolean, prefix: String, output_format: String?, output_reads: String?, interleaved_output: Boolean) -> Record {
    def format = output_format ?: 'bam'
    def reads_to_write = output_reads ?: 'all'
    def valid_formats = ['bam', 'fastq', 'fastq.gz', 'fasta', 'fasta.gz']
    def valid_reads = ['all', 'mapped', 'unmapped']
    if (!(format in valid_formats)) {
        error("Invalid output_format '${format}'. Valid options: ${valid_formats.join(', ')}")
    }
    if (!(reads_to_write in valid_reads)) {
        error("Invalid output_reads '${reads_to_write}'. Valid options: ${valid_reads.join(', ')}")
    }
    // Unsuffixed only for all reads as bam, the module's original output
    def out_prefix = format == 'bam' && reads_to_write == 'all' ? prefix : prefix + '.' + reads_to_write
    def split_pairs = !single_end && !interleaved_output && format != 'bam'
    def files = split_pairs
        ? [out_prefix + '_1.' + format, out_prefix + '_2.' + format]
        : [out_prefix + '.' + format]
    return record(
        key: [all: 'out', mapped: 'outm', unmapped: 'outu'][reads_to_write],
        files: files,
    )
}

// bbmap parameter and file for each requested report, named after the emit
def bbmapAlignReports(prefix: String, reports: List<String>) -> List<List<String>> {
    def valid_reports = [
        'stats',
        'scafstats',
        'covstats',
        'rpkm',
        'covhist',
        'basecov',
        'bincov',
        'bhist',
        'qhist',
        'aqhist',
        'bqhist',
        'lhist',
        'ihist',
        'ehist',
        'qahist',
        'indelhist',
        'mhist',
        'gchist',
        'idhist',
        'bamscript',
    ]
    def requested = reports.findAll { name -> name != null }.toList()
    def unknown = requested.findAll { name -> !(name in valid_reports) }.toList()
    if (unknown) {
        error("Invalid reports '${unknown.join("', '")}'. Valid options: ${valid_reports.join(', ')}")
    }
    def params_by_emit = [stats: 'statsfile']
    return valid_reports
        .findAll { name -> name in requested }
        .collect { name ->
            [params_by_emit[name] ?: name, prefix + '.' + name + '.' + (name == 'bamscript' ? 'sh' : 'txt')]
        }
        .toList()
}
