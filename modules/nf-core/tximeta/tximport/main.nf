// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TXIMETA_TXIMPORT {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        quants: Set<Path>,
        tx2gene: Path,
        quant_type: String,
        tximeta_tximport_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs quants, 'quants/*'
    stageAs file("${moduleDir}/scripts/tximport.r", checkIfExists: true), 'tximport.r'

    output:
    record(
        id: id,
        tpm_gene: file("*gene_tpm.tsv"),
        counts_gene: file("*gene_counts.tsv"),
        counts_gene_length_scaled: file("*gene_counts_length_scaled.tsv"),
        counts_gene_scaled: file("*gene_counts_scaled.tsv"),
        lengths_gene: file("*gene_lengths.tsv"),
        tpm_transcript: file("*transcript_tpm.tsv"),
        counts_transcript: file("*transcript_counts.tsv"),
        counts_transcript_scaled: file("*transcript_counts_scaled.tsv"),
        counts_transcript_dtu_scaled: file("*transcript_counts_dtu_scaled.tsv"),
        lengths_transcript: file("*transcript_lengths.tsv"),
        tx2gene_augmented: file("*tx2gene_augmented.tsv"),
    )

    script:
    def args = tximeta_tximport_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./tximport.r '${args}' '${quant_type}' '${tx2gene.name}' '${prefix}'
    """

    stub:
    """
    touch ${id}.gene_tpm.tsv
    touch ${id}.gene_counts.tsv
    touch ${id}.gene_counts_length_scaled.tsv
    touch ${id}.gene_counts_scaled.tsv
    touch ${id}.gene_lengths.tsv
    touch ${id}.transcript_tpm.tsv
    touch ${id}.transcript_counts.tsv
    touch ${id}.transcript_counts_scaled.tsv
    touch ${id}.transcript_counts_dtu_scaled.tsv
    touch ${id}.transcript_lengths.tsv
    touch ${id}.tx2gene_augmented.tsv
    """
}
