// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COBS_CLASSICCONSTRUCT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        cobs_classicconstruct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.index.cobs_classic"),
    )

    script:
    def args = cobs_classicconstruct_args ?: ''
    def prefix = output_prefix ?: id
    def task_memory_in_bytes = task.memory.toBytes()
    """
    cobs \\
        classic-construct \\
        ${args} \\
        --memory ${task_memory_in_bytes} \\
        --threads ${task.cpus} \\
        ${input} \\
        ${prefix}.index.cobs_classic
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.index.cobs_classic
    """
}
