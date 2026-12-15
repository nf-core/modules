// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRY_SKETCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fairy_sketch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sketch: file("${prefix}/*.bcsp"),
    )

    script:
    def args = fairy_sketch_args ?: ''
    prefix = output_prefix ?: id
    def input_reads = single_end
        ? "-r ${reads.join(' ')}"
        : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    mkdir -p ${prefix}

    fairy \\
        sketch \\
        ${input_reads} \\
        -d ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    def args = fairy_sketch_args ?: ''
    """
    echo "${args}"
    mkdir -p ${prefix}
    touch ${prefix}/${id}.bcsp
    """
}
