// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMCP_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        search_out: Path,
        kmcp_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        result: file("*.gz"),
    )

    script:
    def prefix = output_prefix ?: "${id}.merged"
    """
    kmcp \\
        merge \\
        ${kmcp_merge_args ?: ''} \\
        --threads ${task.cpus} \\
        --out-file ${prefix}.gz \\
        ${search_out}
    """

    stub:
    def prefix = output_prefix ?: "${id}.merged"
    """
    echo "" | gzip > ${prefix}.gz
    """
}
