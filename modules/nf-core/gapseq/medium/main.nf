// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_MEDIUM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        draft: Path,
        pathways: Path,
        gapseq_medium_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        medium: file("*.csv"),
        log: file("*.log", optional: true),
    )

    script:
    def args = gapseq_medium_args ?: ''
    def prefix = output_prefix ?: id
    """
    gapseq \
        medium \
        --model ${draft} \
        --pathway.pred ${pathways} \
        ${args} \
        --output.file ${prefix}-medium.csv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-medium.csv
    """
}
