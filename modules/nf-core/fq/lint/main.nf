// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FQ_LINT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>,
        fq_lint_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        lint: file("*.fq_lint.txt"),
    )

    script:
    def args = fq_lint_args ?: ''
    def prefix = output_prefix ?: id
    """
    fq lint \\
        ${args} \\
        ${fastq.join(' ')} > ${prefix}.fq_lint.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fq_lint.txt
    """
}
