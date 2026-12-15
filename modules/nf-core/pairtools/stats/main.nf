// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_STATS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pairs: Path,
        pairtools_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.pairs.stat"),
    )

    script:
    def args = pairtools_stats_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools stats \\
        ${args} \\
        --nproc-in ${task.cpus} --nproc-out ${task.cpus} \\
        -o ${prefix}.pairs.stat \\
        ${pairs}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pairs.stat
    """
}
