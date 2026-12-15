// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KAIJU_KAIJU2TABLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        db: Path,
        taxon_rank: String,
        kaiju_kaiju2table_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file('*.txt'),
    )

    script:
    def args = kaiju_kaiju2table_args ?: ''
    def prefix = output_prefix ?: id
    """
    dbnodes=`find -L ${db} -name "*nodes.dmp"`
    dbnames=`find -L ${db} -name "*names.dmp"`
    kaiju2table   ${args} \\
        -t \$dbnodes \\
        -n \$dbnames \\
        -r ${taxon_rank} \\
        -o ${prefix}.txt \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
