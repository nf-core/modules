// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_UPDATEBLASTDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        name: String,
        blast_updateblastdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = blast_updateblastdb_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}; cd ${prefix}

    update_blastdb.pl \\
        ${name} \\
        ${args}

    cd ..

    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/${name}.ndb

    """
}
