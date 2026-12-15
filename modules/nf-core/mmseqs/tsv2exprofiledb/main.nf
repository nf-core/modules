// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_TSV2EXPROFILEDB {
    tag "${database}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        database: Path,
        mmseqs_tsv2exprofiledb_args: String?
    )

    output:
    record(
        id: id,
        db_exprofile: file(database.name, type: 'dir'),
    )

    script:
    def args = mmseqs_tsv2exprofiledb_args ?: ''
    """
    DB_PATH_NAME=\$(find -L "${database}/" -name "*_seq.tsv" | sed 's/_seq\\.tsv\$//')

    mmseqs tsv2exprofiledb \\
        \${DB_PATH_NAME} \\
        "\${DB_PATH_NAME}_db" \\
        ${args}

    """

    stub:
    """
    DB_PATH_NAME=\$(find -L "${database}/" -name "*_seq.tsv" | sed 's/_seq\\.tsv\$//')
    touch "\${DB_PATH_NAME}_db"

    """
}
