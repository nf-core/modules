// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_MAKEPADDEDSEQDB {
    tag id
    label 'process_low'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_in: Path,
        mmseqs_makepaddedseqdb_args: String?,
        find_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db_padded: file("${prefix}/", type: 'dir'),
    )

    script:
    def args = mmseqs_makepaddedseqdb_args ?: ''
    def args2 = find_args ?: '*.dbtype'
    prefix = output_prefix ?: id
    if ("${db_in}" == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    DB_TARGET_PATH_NAME=\$(find -L "${db_in}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )
    mkdir -p ${prefix}
    mmseqs \\
        makepaddedseqdb \\
        \$DB_TARGET_PATH_NAME \\
        ${prefix}/${prefix} \\
        ${args}
    """

    stub:
    def args = mmseqs_makepaddedseqdb_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}
    touch ${prefix}/${prefix}.dbtype
    touch ${prefix}/${prefix}.index
    touch ${prefix}/${prefix}.lookup
    touch ${prefix}/${prefix}_h
    touch ${prefix}/${prefix}_h.dbtype
    touch ${prefix}/${prefix}_h.index
    """
}
