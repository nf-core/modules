// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_CRAMSIZE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cram: Path,
        samtools_cramsize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        size: file("*.size"),
    )

    script:
    def args = samtools_cramsize_args ?: ''
    def prefix = output_prefix ?: id
    """
    samtools \\
        cram-size \\
        ${args} \\
        -o ${prefix}.size \\
        ${cram}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.size
    """
}
