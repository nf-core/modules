// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_CREATEDB {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        mmseqs_createdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file("${prefix}/"),
    )

    script:
    def args = mmseqs_createdb_args ?: ''
    prefix = output_prefix ?: id
    def is_compressed = sequence.extension == "gz" ? true : false
    def sequence_name = is_compressed ? sequence.baseName : sequence.name
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${sequence} > ${sequence_name}
    fi

    mkdir -p ${prefix}

    mmseqs \\
        createdb \\
        ${sequence_name} \\
        ${prefix}/${prefix} \\
        ${args}

    """

    stub:
    def args = mmseqs_createdb_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    mkdir -p ${prefix}

    touch ${prefix}/${prefix}
    touch ${prefix}/${prefix}.dbtype
    touch ${prefix}/${prefix}.index
    touch ${prefix}/${prefix}.lookup
    touch ${prefix}/${prefix}.source
    touch ${prefix}/${prefix}_h
    touch ${prefix}/${prefix}_h.dbtype
    touch ${prefix}/${prefix}_h.index

    """
}
