// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAMMA_GAMMA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        gamma_gamma_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gamma: file("*.gamma"),
        psl: file("*.psl"),
        gff: file("*.gff", optional: true),
        fasta: file("*.fasta", optional: true)
    )

    script:
    def args = gamma_gamma_args ?: ''
    def prefix = output_prefix ?: id
    """
    if [[ ${fasta} == *.gz ]]
    then
        FNAME=\$(basename ${fasta} .gz)
        gunzip -f ${fasta}
        GAMMA.py \\
        ${args} \\
        "\${FNAME}" \\
        ${db} \\
        ${prefix}
    else
        GAMMA.py \\
        ${args} \\
        ${fasta} \\
        ${db} \\
        ${prefix}
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gamma
    touch ${prefix}.psl
    touch ${prefix}.gff
    touch ${prefix}.fasta
    """
}
