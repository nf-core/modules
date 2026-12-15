// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICOUNTMINI_SUMMARY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        segmentation: Path,
        icountmini_summary_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary_type: file("*summary_type.tsv"),
        summary_subtype: file("*summary_subtype.tsv"),
        summary_gene: file("*summary_gene.tsv"),
    )

    script:
    def args = icountmini_summary_args ?: ''
    def prefix = output_prefix ?: id
    """
    iCount-Mini summary \\
        ${segmentation} \\
        ${bed} \\
        . \\
        ${args}

    mv summary_type.tsv ${prefix}.summary_type.tsv
    mv summary_subtype.tsv ${prefix}.summary_subtype.tsv
    mv summary_gene.tsv ${prefix}.summary_gene.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.summary_type.tsv
    touch ${prefix}.summary_subtype.tsv
    touch ${prefix}.summary_gene.tsv
    """
}
