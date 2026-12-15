// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_JACCARD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_a: Path,
        input_b: Path,
        genome_file: Path?,
        bedtools_jaccard_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    def genome = genome_file ? "-g ${genome_file}" : ""
    """
    bedtools jaccard \\
        -a ${input_a} \\
        -b ${input_b} \\
        ${genome} \\
        ${bedtools_jaccard_args ?: ''} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
