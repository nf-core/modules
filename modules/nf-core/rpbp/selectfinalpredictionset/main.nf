// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_SELECTFINALPREDICTIONSET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bayes_factors: Path,
        genome_fasta: Path,
        rpbp_selectfinalpredictionset_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predicted: file("${prefix}.bed.gz"),
        dna_fasta: file("${prefix}.dna.fa"),
        protein_fasta: file("${prefix}.protein.fa"),
    )

    script:
    def args = rpbp_selectfinalpredictionset_args ?: ''
    prefix = output_prefix ?: "${id}.predicted-orfs"
    """
    select-final-prediction-set \\
        ${bayes_factors} \\
        ${genome_fasta} \\
        ${prefix}.bed.gz \\
        ${prefix}.dna.fa \\
        ${prefix}.protein.fa \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.predicted-orfs"
    """
    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.dna.fa
    touch ${prefix}.protein.fa
    """
}
