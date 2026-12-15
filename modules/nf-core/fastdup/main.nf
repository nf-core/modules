// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTDUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fastdup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        metrics: file("*.metrics.txt"),
        bai: file("*.bai", optional: true),
        csi: file("*.csi", optional: true),
    )

    script:
    def args = fastdup_args ?: ''
    def prefix = output_prefix ?: id
    if ("${reads}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fastdup \\
        ${args} \\
        --input ${reads} \\
        --metrics ${prefix}.metrics.txt \\
        --output ${prefix}.bam \\
        --num-threads ${task.cpus}

    """

    stub:
    def args = fastdup_args ?: ''
    def prefix = output_prefix ?: id
    def index_command = args.contains("--index-format CSI")
        ? "touch ${prefix}.csi"
        : args.contains("--create-index") ? "touch ${prefix}.bai" : ""

    """

    touch ${prefix}.bam
    ${index_command}
    touch ${prefix}.metrics.txt

    """
}
