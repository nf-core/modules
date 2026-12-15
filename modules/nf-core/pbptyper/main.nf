// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBPTYPER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path?,
        pbptyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        blast: files("*.tblastn.tsv"),
    )

    script:
    def args = pbptyper_args ?: ''
    def db_args = db ? "--db ${db}" : ''
    prefix = output_prefix ?: id
    """
    pbptyper \\
        ${db_args} \\
        ${args} \\
        --prefix ${prefix} \\
        --assembly ${fasta}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}-1A.tblastn.tsv
    touch ${prefix}-2B.tblastn.tsv
    touch ${prefix}-2X.tblastn.tsv
    """
}
