// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VEMBRANE_TABLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        expression: String,
        vembrane_table_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.tsv"),
    )

    script:
    def args = vembrane_table_args ?: ''
    def prefix = output_prefix ?: id
    """
    vembrane table \\
        ${args} \\
        --output ${prefix}.tsv \\
        '${expression}' \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
