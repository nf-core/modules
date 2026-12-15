// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCONTACT3_PREPAREDDATABASES {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_version: String,
        vcontact3_prepareddatabases_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        database: file("${prefix}/", type: 'dir'),
    )

    script:
    prefix = output_prefix ?: id
    def args = vcontact3_prepareddatabases_args ?: ''
    """
    vcontact3 prepare_databases \\
        --get-version ${db_version} \\
        --set-location ${prefix}  \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/version.json
    touch ${prefix}/stub_database.db
    """
}
