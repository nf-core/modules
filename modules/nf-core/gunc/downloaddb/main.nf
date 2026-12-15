// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GUNC_DOWNLOADDB {
    tag db_name
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_name: String,
        gunc_downloaddb_args: String?
    )

    output:
    record(
        id: id,
        db: file("*.dmnd"),
    )

    script:
    def args = gunc_downloaddb_args ?: ''
    """
    gunc download_db . -db ${db_name} ${args}
    """

    stub:

    """
    touch ${db_name}.dmnd
    """
}
