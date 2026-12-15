// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METACACHE_QUERY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: List<Path>,
        do_abundances: Boolean,
        metacache_query_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs db, 'db/*'

    output:
    record(
        id: id,
        mapping_results: file("*mapping.txt"),
        abundances: file("*abundances.txt", optional: true),
    )

    script:
    def args = metacache_query_args ?: ''
    def prefix = output_prefix ?: id
    def input_file = single_end ? reads.join(' ') : "${reads[0]} ${reads[1]} -pairfiles"
    def abundance_opt = do_abundances ? "-abundances ${prefix}.abundances.txt" : ''
    """
    dbmeta=`find -L db/ -name "*.meta" | head -n 1`
    [ -n "\$dbmeta" ] || { echo 'Database file "*.meta" not found!' >&2 ; exit 1 ; }
    metacache \\
        query \\
        \$dbmeta \\
        ${input_file} \\
        ${abundance_opt} \\
        ${args} \\
        -out ${prefix}.mapping.txt
    """

    stub:
    def prefix = output_prefix ?: id
    def abundance_opt = do_abundances ? "-abundances ${prefix}.abundances.txt" : ''
    """
    touch ${prefix}.mapping.txt
    if [ -n "${abundance_opt}" ]; then touch ${prefix}.abundances.txt; fi
    """
}
