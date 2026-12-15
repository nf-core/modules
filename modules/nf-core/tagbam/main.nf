// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAGBAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        tagbam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = tagbam_args ?: ''
    prefix = output_prefix ?: id
    """
    tagbam \\
        ${args} \\
        --threads ${task.cpus} \\
        --input ${bam} \\
        --output-file ${prefix}.bam
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
