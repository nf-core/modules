// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQUTILS_INFO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fastqutils_info_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        info: file("*.txt"),
    )

    script:
    def args = fastqutils_info_args ?: ''
    prefix = output_prefix ?: id
    """
    fastq_info \\
        ${args} \\
        ${reads.join(' ')}

    echo "fastq_utils fastq_info ran and found no issues with ${reads.join(' ')}" > ${prefix}.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
