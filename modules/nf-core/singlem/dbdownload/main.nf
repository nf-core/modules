// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SINGLEM_DBDOWNLOAD {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        singlem_dbdownload_args: String?
    )

    output:
    record(
        singlem_database: file("*.smpkg.zb")
    )

    script:
    def args = singlem_dbdownload_args ?: ''

    """
    singlem \\
        data \\
        --output-directory . \\
        ${args}
    """

    stub:
    """
    touch S4.3.0.GTDB_r220.metapackage_20240523.smpkg.zb
    """
}
