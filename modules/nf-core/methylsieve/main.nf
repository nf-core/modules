// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHYLSIEVE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        fai: Path,
        methylsieve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        summary: file("*.summary.tsv"),
        mbias: file("*.mbias.tsv"),
        conversion_matrix: file("*.conversion-matrix.tsv", optional: true),
        pdf: files("*.pdf"),
    )

    script:
    def args = methylsieve_args ?: ''
    prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    methylsieve \\
        --reference ${fasta} \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --metrics-prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.summary.tsv
    touch ${prefix}.mbias.tsv
    touch ${prefix}.conversion-matrix.tsv
    touch ${prefix}.mbias.pdf
    touch ${prefix}.conversion-matrix.pdf
    """
}
