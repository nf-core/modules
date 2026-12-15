// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEVIOSAM2_LIFT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        clft: Path,
        leviosam2_lift_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    leviosam2 \\
        lift \\
        -t ${task.cpus} \\
        -C ${clft} \\
        -a ${input} \\
        -p ${prefix} \\
        -O bam \\
        ${leviosam2_lift_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
