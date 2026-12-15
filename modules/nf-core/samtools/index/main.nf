// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_INDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        samtools_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("*.{bai,csi,crai}"),
    )

    script:
    def args = samtools_index_args ?: ''
    """
    samtools \\
        index \\
        -@ ${task.cpus} \\
        ${args} \\
        ${input}
    """

    stub:
    def args = samtools_index_args ?: ''
    def extension = input.extension == 'cram'
        ? "crai"
        : args.contains("-c") ? "csi" : "bai"
    """
    touch ${input}.${extension}
    """
}
