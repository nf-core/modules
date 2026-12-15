// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMCP_COMPUTE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Set<Path>,
        kmcp_compute_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs sequences, 'genomes/'

    output:
    record(
        id: id,
        outdir: file(prefix, type: 'dir'),
        info: file("${prefix}/_info.txt"),
    )

    script:
    def args = kmcp_compute_args ?: ''
    prefix = output_prefix ?: id
    """
    kmcp \\
        compute \\
        ${args} \\
        --threads ${task.cpus} \\
        --out-dir ${prefix}/ \\
        --in-dir genomes/
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/_info.txt
    """
}
