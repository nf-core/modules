// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_SENDSKETCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: List<Path>,
        save_sketch: Boolean,
        bbmap_sendsketch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hits: file("${prefix}.txt"),
        sketch: file("${prefix}.query.sketch", optional: true),
    )

    script:
    def args = bbmap_sendsketch_args ?: ''
    prefix = output_prefix ?: id
    def query_used = query[0]
    if (save_sketch && query_used.name == "${prefix}.query.sketch") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def sketch = save_sketch ? "outsketch=\"${prefix}.query.sketch\"" : ''
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[bbmap sendsketch.sh] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    sendsketch.sh -Xmx${avail_mem}M \\
        in="${query_used.name}" \\
        out="${prefix}.txt" \\
        ${sketch} \\
        threads=${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    def args = bbmap_sendsketch_args ?: ''
    def query_used = query[0]
    if (save_sketch && query_used.name == "${prefix}.query.sketch") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def touch_sketch = save_sketch ? "touch \"${prefix}.query.sketch\"" : ''
    """
    echo "${args}"

    touch "${prefix}.txt"
    ${touch_sketch}
    """
}
