// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRTOP_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mirtop_gff: Path,
        mirtop_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("stats/*_stats.txt"),
        log: file("stats/*_stats.log"),
    )

    script:
    def args = mirtop_stats_args ?: ''
    def prefix = output_prefix ?: id
    """
    mirtop \\
        stats \\
        ${args} \\
        --out stats \\
        ${mirtop_gff}

    mv stats/mirtop_stats.log stats/${prefix}_stats.log
    mv stats/mirtop_stats.txt stats/${prefix}_stats.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir stats
    touch stats/${prefix}_stats.txt
    touch stats/${prefix}_stats.log
    """
}
