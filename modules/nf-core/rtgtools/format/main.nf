// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_FORMAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean?,
        input1: Path,
        input2: Path?,
        sam_rg: Path?,
        rtgtools_format_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sdf: file("*.sdf"),
    )

    script:
    def args = rtgtools_format_args ?: ''
    def prefix = output_prefix ?: id
    def single = single_end != null ? single_end : true

    def input = single ? "${input1}" : "--left ${input1} --right ${input2}"
    def rg = sam_rg ? "--sam-rg ${sam_rg}" : ""

    def avail_mem = "3G"
    if (!task.memory) {
        log.info('[RTG format] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = "${(task.memory.toMega() * 0.8).intValue()}M"
    }

    """
    rtg RTG_MEM=${avail_mem} format \\
        ${args} \\
        ${rg} \\
        --output ${prefix}.sdf \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id

    def avail_mem = "3G"
    if (!task.memory) {
        log.info('[RTG format] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = "${(task.memory.toMega() * 0.8).intValue()}M"
    }
    """
    touch ${prefix}.sdf
    """
}
