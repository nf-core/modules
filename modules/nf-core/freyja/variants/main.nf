// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FREYJA_VARIANTS {
    tag id
    label 'process_medium'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        fai: Path,
        freyja_variants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        variants: tuple(file("*.variants.tsv"), file("*.depth.tsv")),
    )

    script:
    def args = freyja_variants_args ?: ''
    def prefix = output_prefix ?: id
    """
    freyja \\
        variants \\
        ${args} \\
        --ref ${fasta} \\
        --variants ${prefix}.variants.tsv \\
        --depths ${prefix}.depth.tsv \\
        ${bam}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.variants.tsv
    touch ${prefix}.depth.tsv

    """
}
