// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOLODECK_EVAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        truth: Path?,
        holodeck_eval_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        eval: file("*.eval.txt"),
    )

    script:
    def args = holodeck_eval_args ?: ''
    def prefix = output_prefix ?: id
    def truth_arg = truth ? "--truth ${truth}" : ""
    """
    holodeck \\
        eval \\
        --mapped ${bam} \\
        ${truth_arg} \\
        --output ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.eval.txt
    """
}
