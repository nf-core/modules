// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFATOOLS_STAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        gfatools_stat_args: String?,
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
    gfatools \\
        stat \\
        ${gfatools_stat_args ?: ''} \\
        ${gfa} \\
        > ${prefix}.stats
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.stats
    """
}
