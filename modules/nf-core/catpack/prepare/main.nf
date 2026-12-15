// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_PREPARE {
    tag id
    label 'process_medium'
    label 'process_long'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_fasta: Path,
        names: Path,
        nodes: Path,
        acc2tax: Path,
        catpack_prepare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file("${prefix}/db/"),
        taxonomy: file("${prefix}/tax/"),
    )

    script:
    def args = catpack_prepare_args ?: ''
    prefix = output_prefix ?: id
    """
    CAT_pack prepare \\
        -n ${task.cpus} \\
        --db_fasta ${db_fasta} \\
        --names ${names} \\
        --nodes ${nodes} \\
        --acc2tax ${acc2tax} \\
        --db_dir ${prefix}/ \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch database.log
    mkdir -p ${prefix}/db
    touch ${prefix}/db/database.dmnd
    touch ${prefix}/db/database.fastaid2LCAtaxid
    touch ${prefix}/db/database.taxids_with_multiple_offspring
    mkdir -p ${prefix}/tax
    touch ${prefix}/tax/nodes.dmp
    touch ${prefix}/tax/names.dmp
    """
}
