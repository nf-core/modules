// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_CLUSTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db: Path,
        diamond_cluster_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = diamond_cluster_args ?: ''
    def prefix = output_prefix ?: id
    def mem = "${task.memory.toKilo()}K"
    def memarg = "-M ${mem}"
    """
    diamond \\
        cluster \\
        ${args} \\
        ${memarg} \\
        -p ${task.cpus} \\
        -d ${db} \\
        -o ${prefix}.tsv
    """

    stub:
    def args = diamond_cluster_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo "${args}"
    touch ${prefix}.tsv
    """
}
