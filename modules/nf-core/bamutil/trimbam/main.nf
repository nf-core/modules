// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMUTIL_TRIMBAM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        trim_left: String,
        trim_right: String,
        bamutil_trimbam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    bam \\
        trimBam \\
        ${bam} \\
        ${prefix}.bam \\
        ${bamutil_trimbam_args ?: ''} \\
        -L ${trim_left} \\
        -R ${trim_right}
    """

    stub:
    def prefix = output_prefix ?: "${id}_trimbam"
    """
    touch ${prefix}.bam
    """
}
