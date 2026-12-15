// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_DRAFT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reactions: Path,
        transporters: Path?,
        pathways: Path,
        gapseq_draft_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        draft: file("*.RDS"),
        xml: file("*.xml"),
        log: file("*.log", optional: true),
    )

    script:
    def args = gapseq_draft_args ?: ''
    def prefix = output_prefix ?: id
    def transporters_arg = transporters ? "-t ${transporters}" : ''
    """
    gapseq \\
        draft \\
        -r ${reactions} \\
        ${transporters_arg} \\
        -p ${pathways} \\
        -n ${prefix} \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-draft.RDS
    touch ${prefix}-draft.xml
    """
}
