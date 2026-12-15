// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_ROCPLOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        rtgtools_rocplot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: file("*.png"),
        svg: file("*.svg"),
    )

    script:
    def args = rtgtools_rocplot_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = "${task.memory.toGiga()}G"
    """
    rtg RTG_MEM=${avail_mem} rocplot \\
        ${args} \\
        --png ${prefix}.png \\
        --svg ${prefix}.svg \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    touch ${prefix}.svg
    """
}
