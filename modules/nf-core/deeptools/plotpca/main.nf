// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_PLOTPCA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        deeptools_plotpca_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        tab: file("*.tab"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    plotPCA \\
        ${deeptools_plotpca_args ?: ''} \\
        --corData ${matrix} \\
        --plotFile ${prefix}.plotPCA.pdf \\
        --outFileNameData ${prefix}.plotPCA.tab
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.plotPCA.pdf
    touch ${prefix}.plotPCA.tab
    """
}
