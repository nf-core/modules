// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQSCAN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fastqscan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    script:
    def args = fastqscan_args ?: ''
    def prefix = output_prefix ?: id
    """
    zcat ${reads} | \\
        fastq-scan \\
        ${args} > ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    """
}
