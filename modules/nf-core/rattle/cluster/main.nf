// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RATTLE_CLUSTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        rattle_cluster_args: String?
    )

    output:
    record(
        id: id,
        clusters: file("clusters.out"),
    )

    script:
    def args = rattle_cluster_args ?: ''
    """
    rattle \\
        cluster ${args} \\
        -t ${task.cpus} \\
        -i ${reads}
    """

    stub:
    """
    touch clusters.out
    """
}
