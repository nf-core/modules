// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBTK_PBMERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        pbtk_pbmerge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, 'input/*'

    output:
    record(
        id: id,
        bam: file("*.bam"),
        pbi: file("*.pbi", optional: true),
    )

    script:
    def args = pbtk_pbmerge_args ?: ''
    def prefix = output_prefix ?: id
    """
    pbmerge \\
        -o ${prefix}.bam \\
        -j ${task.cpus} \\
        ${args} \\
        ${bams.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.pbi
    """
}
