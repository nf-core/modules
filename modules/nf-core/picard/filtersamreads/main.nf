// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_FILTERSAMREADS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        readlist: Path?,
        fasta: Path?,
        filter: String,
        picard_filtersamreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai", optional: true),
    )

    script:
    def args = picard_filtersamreads_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard FilterSamReads] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def fasta_command = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def read_list_command = filter.endsWith('ReadList') ? "--READ_LIST_FILE ${readlist}" : ""
    """
    picard \\
        -Xmx${avail_mem}M \\
        FilterSamReads \\
        ${fasta_command} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.bam \\
        --FILTER ${filter} \\
        ${read_list_command} \\
        ${args}
    """

    stub:
    def args = picard_filtersamreads_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def index_command = args.contains('--CREATE_INDEX true') ? "touch ${prefix}.bai" : ""
    """
    echo ${args}
    touch ${prefix}.bam
    ${index_command}
    """
}
