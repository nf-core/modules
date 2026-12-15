// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KAIJU_KAIJU {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: List<Path>,
        kaiju_kaiju_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file('*.tsv'),
    )

    script:
    def args = kaiju_kaiju_args ?: ''
    prefix = output_prefix ?: id
    def input = single_end ? "-i ${reads.join(' ')}" : "-i ${reads[0]} -j ${reads[1]}"

    def db_list = db.size() > 1 ? db : db[0].listDirectory()

    if (!db_list.find { db_files -> db_files.name.endsWith('names.dmp') } || !db_list.find { db_files -> db_files.name.endsWith('nodes.dmp') }) {
        error('[KAIJU_KAIJU] Module error: Missing one of `nodes.dmp`, `names.dmp`. Check input.')
    }
    """
    dbnodes=`find -L ${db.join(' ')} -name "*nodes.dmp"`
    dbname=`find -L ${db.join(' ')} -name "*.fmi" -not -name "._*"`
    kaiju \\
        ${args} \\
        -z ${task.cpus} \\
        -t \$dbnodes \\
        -f \$dbname \\
        -o ${prefix}.tsv \\
        ${input}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
