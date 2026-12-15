// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAGECK_MLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count_table: Path,
        design_matrix: Path,
        mageck_mle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gene_summary: file("*.gene_summary.txt"),
        sgrna_summary: file("*.sgrna_summary.txt"),
    )

    script:
    def args = mageck_mle_args ?: ''
    def prefix = output_prefix ?: id

    """
    mageck \\
        mle \\
        ${args} \\
        --threads ${task.cpus} \\
        -k ${count_table} \\
        -d ${design_matrix} \\
        -n ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.gene_summary.txt
    touch ${prefix}.sgrna_summary.txt
    """
}
