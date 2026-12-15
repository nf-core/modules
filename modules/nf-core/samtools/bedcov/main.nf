// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_BEDCOV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        bed: Path,
        fasta: Path?,
        fasta_index: Path?,
        samtools_bedcov_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage: file("*.tsv"),
    )

    script:
    def args = samtools_bedcov_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""

    """
    samtools \\
        bedcov \\
        ${args} \\
        ${reference} \\
        ${bed} \\
        ${input} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.tsv
    """
}
