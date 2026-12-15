// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIDDIT_COV {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path?,
        fasta: Path?,
        tiddit_cov_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cov: file("${prefix}.bed", optional: true),
        wig: file("${prefix}.wig", optional: true),
    )

    script:
    def args = tiddit_cov_args ?: ''
    prefix = output_prefix ?: id
    def reference = fasta ? "--ref ${fasta}" : ""
    """
    tiddit \\
        --cov \\
        -o ${prefix} \\
        ${args} \\
        --bam ${input} \\
        ${reference}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" > ${prefix}.wig
    echo "" > ${prefix}.bed
    """
}
