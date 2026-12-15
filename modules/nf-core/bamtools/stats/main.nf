// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMTOOLS_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bamtools_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.stats"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    bamtools \\
        stats \\
        -in ${bam} \\
        ${bamtools_stats_args ?: ''} \\
        >${prefix}.bam.stats
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam.stats
    """
}
