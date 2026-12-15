// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WIPERTOOLS_FASTQGATHER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>,
        wipertools_fastqgather_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gathered_fastq: file("${prefix}.fastq.gz"),
    )

    script:
    def args = wipertools_fastqgather_args ?: ''
    prefix = output_prefix ?: "${id}_gather"
    def fastq_string = fastq.collect { file -> file.name }.toSorted().join(" ")

    // Check if the output file name is in the list of input files
    if (fastq.any { file -> file.name == "${prefix}.fastq.gz" }) {
        error('Output file name "${prefix}.fastq.gz" matches one of the input files. Use "output_prefix" to disambiguate!.')
    }

    """
    wipertools \\
        fastqgather \\
        -i ${fastq_string} \\
        -o ${prefix}.fastq.gz \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_gather"

    // Check if the output file name is in the list of input files
    if (fastq.any { file -> file.name == "${prefix}.fastq.gz" }) {
        error('Output file name "${prefix}.fastq.gz" matches one of the input files. Use "output_prefix" to disambiguate!.')
    }
    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
