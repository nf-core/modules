// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRUVARI_SEGMENT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        truvari_segment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = truvari_segment_args ?: ''
    def prefix = output_prefix ?: id
    """
    truvari \\
        segment \\
        -o ${prefix}.vcf \\
        ${args} \\
        ${vcf}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf

    """
}
