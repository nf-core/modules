// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_LIFTOVER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        chain: Path,
        ucsc_liftover_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        lifted: file("*.lifted.bed"),
        unlifted: file("*.unlifted.bed"),
    )

    script:
    def args = ucsc_liftover_args ?: ''
    def prefix = output_prefix ?: id
    """
    liftOver \\
        ${args} \
        ${bed} \\
        ${chain} \\
        ${prefix}.lifted.bed \\
        ${prefix}.unlifted.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.lifted.bed
    touch ${prefix}.unlifted.bed
    """
}
