// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_PLOTPROFILE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        deeptools_plotprofile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        table: file("*.tab"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    plotProfile \\
        ${deeptools_plotprofile_args ?: ''} \\
        --matrixFile ${matrix} \\
        --outFileName ${prefix}.plotProfile.pdf \\
        --outFileNameData ${prefix}.plotProfile.tab
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.plotProfile.pdf
    touch ${prefix}.plotProfile.tab
    """
}
