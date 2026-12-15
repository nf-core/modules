// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MLST {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mlst_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = mlst_args ?: ''
    def prefix = output_prefix ?: id
    """
    mlst \\
        ${args} \\
        --threads ${task.cpus} \\
        ${fasta} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
