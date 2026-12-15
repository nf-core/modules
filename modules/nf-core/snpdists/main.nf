// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPDISTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        snpdists_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = snpdists_args ?: ''
    def prefix = output_prefix ?: id
    """
    snp-dists \\
        ${args} \\
        ${alignment} > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
