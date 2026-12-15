// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CIRCEXPLORER2_ANNOTATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        junctions: Path,
        fasta: Path,
        gene_annotation: Path,
        circexplorer2_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = circexplorer2_annotate_args ?: ''
    def prefix = output_prefix ?: id
    """
    CIRCexplorer2 \\
        annotate \\
        -r ${gene_annotation} \\
        -g ${fasta} \\
        -b ${junctions} \\
        -o ${prefix}.txt \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
