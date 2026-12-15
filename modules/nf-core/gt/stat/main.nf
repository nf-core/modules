// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GT_STAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        gt_stat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("${prefix}.yml"),
    )

    script:
    def args = gt_stat_args ?: ''
    prefix = output_prefix ?: id
    """
    gt \\
        stat \\
        ${args} \\
        ${gff3} \\
        > ${prefix}.yml
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.yml
    """
}
