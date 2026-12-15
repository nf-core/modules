// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RUNDBCAN_DATABASE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    output:
    record(
        dbcan_db: file("dbcan_db", type: 'dir')
    )

    script:
    """
    run_dbcan database \\
        --db_dir dbcan_db \\
        --aws_s3
    """

    stub:
    """
    mkdir -p dbcan_db
    """
}
