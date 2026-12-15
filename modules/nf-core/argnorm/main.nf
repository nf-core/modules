// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARGNORM {
    tag id
    label 'process_low'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_tsv: Path,
        tool: String?,
        db: String?,
        argnorm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = argnorm_args ?: ''
    def prefix = output_prefix ?: id
    def db_args = db ? "--db ${db}" : ""
    if (!tool) {
        error('Tool not provided.')
    }
    if ((tool in ["abricate"]) && !db) {
        error("${tool} requires a database but <db> not provided.")
    }

    """
    argnorm \\
        ${tool} \\
        -i ${input_tsv} \\
        -o ${prefix} \\
        ${db_args} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    if (!tool) {
        error('Tool not provided.')
    }
    if ((tool in ["abricate"]) && !db) {
        error("${tool} requires a database but <db> not provided.")
    }

    """
    touch ${prefix}
    """
}
