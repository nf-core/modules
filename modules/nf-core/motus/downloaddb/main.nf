// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOTUS_DOWNLOADDB {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        motus_downloaddb_script: Path,
        motus_downloaddb_args: String?
    )

    output:
    record(
        id: id,
        db: file("db_mOTU/", type: 'dir'),
    )

    script:
    def args = motus_downloaddb_args ?: ''
    def software = "${motus_downloaddb_script.simpleName}_copy.py"
    """
    ## must copy script file to working directory,
    ## otherwise the reference_db will be download to bin folder
    ## other than current directory
    cp ${motus_downloaddb_script} ${software}
    python ${software} \\
        ${args} \\
        -t ${task.cpus}
    """

    stub:
    """
    mkdir db_mOTU
    """
}
