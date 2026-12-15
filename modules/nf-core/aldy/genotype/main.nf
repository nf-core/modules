// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ALDY_GENOTYPE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        fasta: Path?,
        gene: String,
        profile: String,
        aldy_genotype_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aldy: file("*.aldy"),
        log: file("*.log"),
    )

    script:
    def args = aldy_genotype_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ''
    """
    aldy \\
        genotype \\
        ${args} \\
        --gene ${gene} \\
        --profile ${profile} \\
        ${reference} \\
        --output ${prefix}.aldy \\
        --log ${prefix}.log \\
        ${input}
    """

    stub:
    def args = aldy_genotype_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.aldy
    touch ${prefix}.log
    """
}
