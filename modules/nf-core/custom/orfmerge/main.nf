// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_ORFMERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed12s: Set<Path>,
        tsvs: Set<Path>,
        custom_orfmerge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bed12s, 'beds/*'
    stageAs tsvs, 'tsvs/*'
    stageAs file("${moduleDir}/scripts/orfmerge.py", checkIfExists: true), 'orfmerge.py'

    output:
    record(
        id: id,
        bed12: file("${prefix}.bed12"),
        catalogue_tsv: file("${prefix}.tsv"),
        orf_to_gene_tsv: file("${prefix}.orf_to_gene.tsv"),
        multiqc: file("${prefix}.mqc.tsv"),
        consensus_bed12: file("${prefix}.consensus.bed12"),
        consensus_tsv: file("${prefix}.consensus.tsv"),
        consensus_orf_to_gene_tsv: file("${prefix}.consensus.orf_to_gene.tsv"),
    )

    script:
    prefix = output_prefix ?: "${id}.catalogue"
    def args = custom_orfmerge_args ?: ''
    """
    ./orfmerge.py '${prefix}' '${args}'
    """

    stub:
    prefix = output_prefix ?: "${id}.catalogue"
    """
    touch ${prefix}.bed12
    touch ${prefix}.tsv
    touch ${prefix}.orf_to_gene.tsv
    touch ${prefix}.mqc.tsv
    touch ${prefix}.consensus.bed12
    touch ${prefix}.consensus.tsv
    touch ${prefix}.consensus.orf_to_gene.tsv
    """
}
