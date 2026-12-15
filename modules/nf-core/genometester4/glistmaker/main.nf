// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENOMETESTER4_GLISTMAKER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        genometester4_glistmaker_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        list: file("*.list"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    glistmaker \\
        ${fasta} \\
        ${genometester4_glistmaker_args ?: ''} \\
        --num_threads ${task.cpus} \\
        -o ${prefix}
    mv ${prefix}_*.list ${prefix}.list
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.list
    """
}
