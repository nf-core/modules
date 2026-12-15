// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: Set<Path>,
        fgumi_merge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, '?/*'

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    fgumi \\
        merge \\
        --output ${prefix}.bam \\
        --threads ${task.cpus} \\
        ${fgumi_merge_args ?: ''} \\
        ${bams.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
