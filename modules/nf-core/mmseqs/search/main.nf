// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_SEARCH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_query: Path,
        db_target: Path,
        mmseqs_search_args: String?,
        find_args: String?,
        find_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db_search: file("${prefix}/", type: 'dir'),
    )

    script:
    def args = mmseqs_search_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    def args3 = find_args2 ?: "*.dbtype"
    prefix = output_prefix ?: id

    if ("${db_query}" == prefix || "${db_target}" == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mkdir -p ${prefix}

    # Extract files with specified args based suffix | remove suffix | isolate longest common substring of files
    DB_QUERY_PATH_NAME=\$(find -L "${db_query}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )
    DB_TARGET_PATH_NAME=\$(find -L "${db_target}/" -maxdepth 1 -name "${args3}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    mmseqs \\
        search \\
        \$DB_QUERY_PATH_NAME \\
        \$DB_TARGET_PATH_NAME \\
        ${prefix}/${prefix} \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus}

    """

    stub:
    def args = mmseqs_search_args ?: ''
    prefix = output_prefix ?: id
    if ("${db_query}" == prefix || "${db_target}" == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo ${args}
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.{0..9}
    touch ${prefix}/${prefix}.dbtype
    touch ${prefix}/${prefix}.index

    """
}
