// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOBAMBAM_BAMMERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Set<Path>,
        biobambam_bammerge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        bam_index: file("*.bai", optional: true),
        checksum: file("*.md5", optional: true),
    )

    script:
    def args = biobambam_bammerge_args ?: ''
    prefix = output_prefix ?: id
    def input_string = bam.join(" I=")

    """
    bammerge \\
        I=${input_string} \\
        ${args} \\
        > ${prefix}.bam
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.bam
    """
}
