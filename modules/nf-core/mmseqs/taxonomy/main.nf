// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_TAXONOMY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_query: Path,
        db_target: Path,
        mmseqs_taxonomy_args: String?,
        find_args: String?,
        find_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db_taxonomy: file("${prefix}_taxonomy"),
    )

    script:
    def args = mmseqs_taxonomy_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    //represents the db_query
    def args3 = find_args2 ?: "*.dbtype"
    //represents the db_target
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}_taxonomy

    # Extract files with specified args based suffix | remove suffix | isolate longest common substring of files
    DB_QUERY_PATH_NAME=\$(find -L "${db_query}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )
    DB_TARGET_PATH_NAME=\$(find -L "${db_target}/" -maxdepth 1 -name "${args3}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    mmseqs \\
        taxonomy \\
        \$DB_QUERY_PATH_NAME \\
        \$DB_TARGET_PATH_NAME \\
        ${prefix}_taxonomy/${prefix} \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus}

    """

    stub:
    def args = mmseqs_taxonomy_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    mkdir -p ${prefix}_taxonomy
    touch ${prefix}_taxonomy/${prefix}.{0..25}
    touch ${prefix}_taxonomy/${prefix}.dbtype
    touch ${prefix}_taxonomy/${prefix}.index

    """
}
