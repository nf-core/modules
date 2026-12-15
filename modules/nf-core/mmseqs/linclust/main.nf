// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_LINCLUST {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_input: Path,
        mmseqs_linclust_args: String?,
        find_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db_cluster: file("${prefix}/"),
    )

    script:
    def args = mmseqs_linclust_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    prefix = output_prefix ?: id
    if ("${db_input}" == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    mkdir -p ${prefix}
    # Extract files with specified args based suffix | remove suffix | isolate longest common substring of files
    DB_INPUT_PATH_NAME=\$(find -L "${db_input}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' |  sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    mmseqs \\
        linclust \\
        \$DB_INPUT_PATH_NAME \\
        ${prefix}/${prefix} \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus}

    """

    stub:
    def args = mmseqs_linclust_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    mkdir -p ${prefix}

    touch ${prefix}/${prefix}.{0..9}
    touch ${prefix}/${prefix}.dbtype
    touch ${prefix}/${prefix}.index

    """
}
