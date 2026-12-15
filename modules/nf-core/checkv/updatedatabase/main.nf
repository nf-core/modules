// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKV_UPDATEDATABASE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path?,
        db: Path?,
        checkv_updatedatabase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        checkv_db: files("${prefix}/*"),
    )

    script:
    def args = checkv_updatedatabase_args ?: ''
    prefix = output_prefix ?: id
    def checkv_db = db?.name ?: ''
    def update_sequence = fasta?.name ?: ''
    """
    checkv update_database \\
        --threads ${task.cpus} \\
        ${args} \\
        ${checkv_db} \\
        ./${prefix}/  \\
        ${update_sequence}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/
    touch ${prefix}/README.txt
    """
}
