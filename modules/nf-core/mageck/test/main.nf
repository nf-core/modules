// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAGECK_TEST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count_table: Path,
        mageck_test_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gene_summary: files("*.gene_summary.txt"),
        sgrna_summary: files("*.sgrna_summary.txt"),
        r_script: file("*.R", optional: true),
    )

    script:
    def args = mageck_test_args ?: ''
    def prefix = output_prefix ?: id

    """
    mageck  \\
        test \\
        ${args} \\
        -k ${count_table} \\
        -n ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gene_summary.txt
    touch ${prefix}.sgrna_summary.txt
    touch ${prefix}.R
    """
}
