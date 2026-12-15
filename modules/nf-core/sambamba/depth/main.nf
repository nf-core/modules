// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMBAMBA_DEPTH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path?,
        mode: String,
        sambamba_depth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = sambamba_depth_args ?: ''
    def prefix = output_prefix ?: id
    if (!['region', 'window', 'base'].contains(mode)) {
        error("Mode needs to be one of: region, window, base")
    }
    def bed_arg = bed ? "--regions ${bed}" : ''

    """
    sambamba \\
        depth \\
        ${mode} \\
        ${bed_arg} \\
        ${args} \\
        -t ${task.cpus} \\
        -o ${prefix}.bed \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
