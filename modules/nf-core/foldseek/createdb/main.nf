// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDSEEK_CREATEDB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        foldseek_createdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = foldseek_createdb_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    foldseek \\
        createdb \\
        ${pdb} \\
        ${prefix}/${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}
    touch ${prefix}/${prefix}_ca
    touch ${prefix}/${prefix}_ca.dbtype
    touch ${prefix}/${prefix}_ca.index
    touch ${prefix}/${prefix}_h
    touch ${prefix}/${prefix}_h.dbtype
    touch ${prefix}/${prefix}_h.index
    touch ${prefix}/${prefix}_ss
    touch ${prefix}/${prefix}_ss.dbtype
    touch ${prefix}/${prefix}_ss.index
    touch ${prefix}/${prefix}.dbtype
    touch ${prefix}/${prefix}.index
    touch ${prefix}/${prefix}.lookup
    touch ${prefix}/${prefix}.source
    """
}
