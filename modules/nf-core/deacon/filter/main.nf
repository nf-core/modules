// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEACON_FILTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index: Path,
        reads: List<Path>,
        deacon_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq_filtered: files("${prefix}*.fq.gz"),
        log: file("${prefix}.json"),
        debug: file("${prefix}.debug.tsv.gz", optional: true),
    )

    script:
    def args = deacon_filter_args ?: ''
    prefix = output_prefix ?: id
    def paired = reads.size() > 1
    def fastq_out = paired ? ["${prefix}_1.fq.gz", "${prefix}_2.fq.gz"] : ["${prefix}.fq.gz"]
    if (reads.any { read -> read.name in fastq_out }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def output_reads = paired ? "-o ${fastq_out[0]} -O ${fastq_out[1]}" : "-o ${fastq_out[0]}"
    // --debug needs a path: the module names it so that the file is declared as an output
    def debug_flag = args.contains('--debug') ? "--debug ${prefix}.debug.tsv.gz" : ''
    def args_corrected = args.replaceAll(/--debug(?:[ =]+[^-\s]\S*)?/, '').trim()
    """
    deacon \\
        filter \\
        --threads ${task.cpus} \\
        ${args_corrected} \\
        ${debug_flag} \\
        --summary ${prefix}.json \\
        -d ${index} \\
        ${reads.join(' ')} \\
        ${output_reads}
    """

    stub:
    def args = deacon_filter_args ?: ''
    prefix = output_prefix ?: id
    def fastq_out = reads.size() > 1 ? ["${prefix}_1.fq.gz", "${prefix}_2.fq.gz"] : ["${prefix}.fq.gz"]
    def debug_stub = args.contains('--debug') ? "echo | gzip > ${prefix}.debug.tsv.gz" : ''
    """
    for fastq in ${fastq_out.join(' ')}; do
        echo | gzip > \$fastq
    done
    touch ${prefix}.json
    ${debug_stub}
    """
}
