// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_COVERAGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment_file: Path,
        alignment_index: Path,
        interval: Path,
        fasta: Path?,
        fai: Path?,
        cnvkit_coverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage: file("*.cnn"),
    )

    script:
    def args = cnvkit_coverage_args ?: ''
    def prefix = output_prefix ?: id // prefix is used to distinguish between target and antitarget files in output.
    def reference = fasta ? "--fasta ${fasta}" : ""

    """
    cnvkit.py \\
        coverage \\
            ${alignment_file} \\
            ${interval} \\
            ${reference} \\
            ${args} \\
            --processes ${task.cpus} \\
            --output ${prefix}.cnn
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.cnn
    """
}
