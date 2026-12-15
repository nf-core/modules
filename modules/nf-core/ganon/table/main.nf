// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GANON_TABLE {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tre: List<Path>,
        ganon_table_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = ganon_table_args ?: ''
    def prefix = output_prefix ?: id
    """
    ganon \\
        table \\
        --input ${tre.join(' ')} \\
        --output-file ${prefix}.txt \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.txt

    """
}
