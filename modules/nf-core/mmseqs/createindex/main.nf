// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_CREATEINDEX {
    tag id
    label 'process_high'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db: Path,
        mmseqs_createindex_args: String?,
        find_args: String?
    )

    output:
    record(
        id: id,
        db_indexed: file(db.name, type: 'dir'),
    )

    script:
    def args = mmseqs_createindex_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    """
    DB_INPUT_PATH_NAME=\$(find -L "${db}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' |  sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    mmseqs \\
        createindex \\
        \${DB_INPUT_PATH_NAME} \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus} \\
        --split-memory-limit ${(task.memory.toGiga() * 8).intdiv(10)}G

    """

    stub:
    def args2 = find_args ?: "*.dbtype"
    """
    DB_INPUT_PATH_NAME=\$(find -L "${db}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' |  sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    touch "\${DB_INPUT_PATH_NAME}.idx"

    """
}
