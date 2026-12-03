// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_ALIGN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/5671f8753e132d88fd7f82d421c22cb9665f027d904bdb4ad19711d615d947db/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:5e1b6b53d1deccb4'}"

    input:
    tuple val(meta), path(fastq)
    tuple val(meta2), path(ref)
    tuple val(output_format), val(output_reads), val(interleaved_output)
    val save_stats
    val save_scafstats
    val save_covstats
    val save_rpkm
    val save_covhist
    val save_basecov
    val save_bincov
    val save_bhist
    val save_qhist
    val save_aqhist
    val save_bqhist
    val save_lhist
    val save_ihist
    val save_ehist
    val save_qahist
    val save_indelhist
    val save_mhist
    val save_gchist
    val save_idhist
    val save_bamscript

    output:
    tuple val(meta), path(out_bam)                  , optional: true, emit: bam
    tuple val(meta), path(out_reads)                , optional: true, emit: reads
    tuple val(meta2), path(built_index)             , optional: true, emit: index
    tuple val(meta), path("${prefix}.bbmap.log")    , emit: log
    tuple val(meta), path("${prefix}.stats.txt")    , optional: true, emit: stats
    tuple val(meta), path("${prefix}.scafstats.txt"), optional: true, emit: scafstats
    tuple val(meta), path("${prefix}.covstats.txt") , optional: true, emit: covstats
    tuple val(meta), path("${prefix}.rpkm.txt")     , optional: true, emit: rpkm
    tuple val(meta), path("${prefix}.covhist.txt")  , optional: true, emit: covhist
    tuple val(meta), path("${prefix}.basecov.txt")  , optional: true, emit: basecov
    tuple val(meta), path("${prefix}.bincov.txt")   , optional: true, emit: bincov
    tuple val(meta), path("${prefix}.bhist.txt")    , optional: true, emit: bhist
    tuple val(meta), path("${prefix}.qhist.txt")    , optional: true, emit: qhist
    tuple val(meta), path("${prefix}.aqhist.txt")   , optional: true, emit: aqhist
    tuple val(meta), path("${prefix}.bqhist.txt")   , optional: true, emit: bqhist
    tuple val(meta), path("${prefix}.lhist.txt")    , optional: true, emit: lhist
    tuple val(meta), path("${prefix}.ihist.txt")    , optional: true, emit: ihist
    tuple val(meta), path("${prefix}.ehist.txt")    , optional: true, emit: ehist
    tuple val(meta), path("${prefix}.qahist.txt")   , optional: true, emit: qahist
    tuple val(meta), path("${prefix}.indelhist.txt"), optional: true, emit: indelhist
    tuple val(meta), path("${prefix}.mhist.txt")    , optional: true, emit: mhist
    tuple val(meta), path("${prefix}.gchist.txt")   , optional: true, emit: gchist
    tuple val(meta), path("${prefix}.idhist.txt")   , optional: true, emit: idhist
    tuple val(meta), path("${prefix}.bamscript.sh") , optional: true, emit: bamscript
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    outputs = bbmapAlignOutputs(meta, prefix, output_format, output_reads, interleaved_output)
    out_bam = outputs.files.findAll { file_name -> file_name.endsWith('.bam') }
    out_reads = outputs.files - out_bam
    // Only a fasta reference makes bbmap write the index; a staged index named 'ref' must not be re-emitted
    built_index = ref.isDirectory() ? [] : ['ref']

    def fastq_files = fastq instanceof List ? fastq : [fastq]
    def input = fastq_files.size() == 2 ? "in=\"${fastq_files[0].name}\" in2=\"${fastq_files[1].name}\"" :
        meta.single_end ? "in=\"${fastq_files[0].name}\"" : "in=\"${fastq_files[0].name}\" interleaved=t"
    def reports = bbmapAlignReports(prefix, [
        stats: save_stats, scafstats: save_scafstats, covstats: save_covstats, rpkm: save_rpkm, covhist: save_covhist,
        basecov: save_basecov, bincov: save_bincov, bhist: save_bhist, qhist: save_qhist, aqhist: save_aqhist,
        bqhist: save_bqhist, lhist: save_lhist, ihist: save_ihist, ehist: save_ehist, qahist: save_qahist,
        indelhist: save_indelhist, mhist: save_mhist, gchist: save_gchist, idhist: save_idhist, bamscript: save_bamscript
    ])
    def report_args = reports.collect { param, report_file -> "${param}=\"${report_file}\"" }.join(' ')
    def output = outputs.files.size() == 2 ?
        "${outputs.key}=\"${outputs.files[0]}\" ${outputs.key}2=\"${outputs.files[1]}\"" :
        "${outputs.key}=\"${outputs.files[0]}\""
    // An output named like a staged input makes bbmap fail, or clobbers the input with overwrite=t
    if ( (outputs.files + reports.values() + built_index).any { file_name -> file_name in fastq_files*.name + [ref.name] } ) {
        error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    }
    // bbmap can exit 0 without writing an output; only uncompressed fastq/fasta and the reports may be empty
    def check_outputs = (outputs.files + reports.values()).collect { file_name ->
        def test_flag = file_name.endsWith('.bam') || file_name.endsWith('.gz') ? '-s' : '-e'
        "test ${test_flag} \"${file_name}\" || { echo 'ERROR: bbmap did not write ${file_name}' >&2; exit 1; }"
    }.join('\n    ')

    // A directory named 'ref' is found by bbmap on its own; any other directory must contain 'ref'
    def db = ''
    if ( ref.isDirectory() ) {
        if ( ref.name != 'ref' ) {
            db = "path=\"${ref.name}\""
        }
    } else {
        db = "ref=\"${ref.name}\""
    }

    """
    bbmap.sh \\
        $db \\
        $input \\
        $output \\
        $report_args \\
        $args \\
        threads=$task.cpus \\
        -Xmx${task.memory.toGiga()}g \\
        >| "${prefix}.bbmap.log" 2>&1

    ${check_outputs}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    outputs = bbmapAlignOutputs(meta, prefix, output_format, output_reads, interleaved_output)
    out_bam = outputs.files.findAll { file_name -> file_name.endsWith('.bam') }
    out_reads = outputs.files - out_bam
    built_index = ref.isDirectory() ? [] : ['ref']
    def create_outputs = outputs.files.collect { file_name ->
        file_name.endsWith('.gz') ? "echo '' | gzip > \"${file_name}\"" : "touch \"${file_name}\""
    }.join('\n    ')
    def reports = bbmapAlignReports(prefix, [
        stats: save_stats, scafstats: save_scafstats, covstats: save_covstats, rpkm: save_rpkm, covhist: save_covhist,
        basecov: save_basecov, bincov: save_bincov, bhist: save_bhist, qhist: save_qhist, aqhist: save_aqhist,
        bqhist: save_bqhist, lhist: save_lhist, ihist: save_ihist, ehist: save_ehist, qahist: save_qahist,
        indelhist: save_indelhist, mhist: save_mhist, gchist: save_gchist, idhist: save_idhist, bamscript: save_bamscript
    ])
    def touch_reports = reports.values().collect { report_file -> "touch \"${report_file}\"" }.join('\n    ')
    // Keep in sync with the bbmap/index stub
    def create_index = built_index ? [
        'mkdir -p ref/genome/1 ref/index/1',
        'echo "" | gzip > ref/genome/1/chr1.chrom.gz',
        'echo "" | gzip > ref/genome/1/scaffolds.txt.gz',
        'touch ref/genome/1/info.txt ref/genome/1/summary.txt ref/index/1/chr1_index_k13_c15_b1.block',
        'echo "" | gzip > ref/index/1/chr1_index_k13_c15_b1.block2.gz'
    ].join('\n    ') : ''
    """
    ${create_outputs}
    ${touch_reports}
    ${create_index}
    touch "${prefix}.bbmap.log"
    """
}

// Shared by script and stub so both validate and name outputs identically
def bbmapAlignOutputs(meta, prefix, output_format, output_reads, interleaved_output) {
    def format = output_format ?: 'bam'
    def reads_to_write = output_reads ?: 'all'
    def valid_formats = ['bam', 'fastq', 'fastq.gz', 'fasta', 'fasta.gz']
    def valid_reads = ['all', 'mapped', 'unmapped']
    if ( !(format in valid_formats) ) {
        error "Invalid output_format '${format}'. Valid options: ${valid_formats.join(', ')}"
    }
    if ( !(reads_to_write in valid_reads) ) {
        error "Invalid output_reads '${reads_to_write}'. Valid options: ${valid_reads.join(', ')}"
    }
    // Unsuffixed only for all reads as bam, the module's original output
    def out_prefix = format == 'bam' && reads_to_write == 'all' ? prefix : "${prefix}.${reads_to_write}"
    def split_pairs = !meta.single_end && !interleaved_output && format != 'bam'
    def files = split_pairs ?
        [ "${out_prefix}_1.${format}", "${out_prefix}_2.${format}" ] :
        [ "${out_prefix}.${format}" ]
    return [
        key  : [ all: 'out', mapped: 'outm', unmapped: 'outu' ][reads_to_write],
        files: files.collect { file_name -> file_name.toString() }
    ]
}

// bbmap parameter and file for each requested report, named after the emit
def bbmapAlignReports(prefix, saves) {
    def params_by_emit = [ stats: 'statsfile' ]
    return saves.findAll { _emit_name, save -> save }.collectEntries { emit_name, _save ->
        [ (params_by_emit[emit_name] ?: emit_name): "${prefix}.${emit_name}.${emit_name == 'bamscript' ? 'sh' : 'txt'}".toString() ]
    }
}
