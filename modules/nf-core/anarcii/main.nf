// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANARCII {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        seq_type: String,
        anarcii_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        anarcii: file("*.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    anarcii \\
        -t ${seq_type} \\
        -n ${task.cpus} \\
        ${anarcii_args ?: ''} \\
        -o ${prefix}.csv \\
        ${fasta}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo ${anarcii_args ?: ''}

    touch ${prefix}.csv
    """
}
