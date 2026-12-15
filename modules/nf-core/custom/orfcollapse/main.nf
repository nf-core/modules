// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_ORFCOLLAPSE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed12: Path,
        catalogue_tsv: Path,
        orf_to_gene_tsv: Path,
        aa_fasta: Path,
        cluster_tsv: Path,
        custom_orfcollapse_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bed12, 'input/*'
    stageAs catalogue_tsv, 'input/*'
    stageAs orf_to_gene_tsv, 'input/*'
    stageAs aa_fasta, 'input/*'
    stageAs cluster_tsv, 'input/*'
    stageAs file("${moduleDir}/scripts/orfcollapse.py", checkIfExists: true), 'orfcollapse.py'

    output:
    record(
        id: id,
        bed12: file("${prefix}.bed12"),
        catalogue_tsv: file("${prefix}.tsv"),
        orf_to_gene_tsv: file("${prefix}.orf_to_gene.tsv"),
        multiqc: file("${prefix}.mqc.tsv"),
        aa_fasta: file("${prefix}.fasta"),
        consensus_bed12: file("${prefix}.consensus.bed12"),
        consensus_tsv: file("${prefix}.consensus.tsv"),
        consensus_orf_to_gene_tsv: file("${prefix}.consensus.orf_to_gene.tsv"),
    )

    script:
    prefix = output_prefix ?: "${id}.catalogue"
    def args = custom_orfcollapse_args ?: ''
    """
    ./orfcollapse.py \\
        '${args}' \\
        '${prefix}' \\
        '${catalogue_tsv}' \\
        '${bed12}' \\
        '${aa_fasta}' \\
        '${cluster_tsv}' \\
        '${orf_to_gene_tsv}'
    """

    stub:
    prefix = output_prefix ?: "${id}.catalogue"
    """
    touch ${prefix}.bed12 ${prefix}.tsv ${prefix}.orf_to_gene.tsv ${prefix}.mqc.tsv ${prefix}.fasta
    touch ${prefix}.consensus.bed12 ${prefix}.consensus.tsv ${prefix}.consensus.orf_to_gene.tsv
    """
}
