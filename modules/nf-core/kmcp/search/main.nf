// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMCP_SEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        kmcp_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        result: file("*.gz"),
    )

    script:
    def args = kmcp_search_args ?: ''
    def prefix = output_prefix ?: id
    def input = single_end ? reads.join(' ') : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    kmcp \\
        search \\
        ${args} \\
        --threads ${task.cpus} \\
        --db-dir ${db} \\
        ${input} \\
        --out-file ${prefix}.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.gz
    """
}
