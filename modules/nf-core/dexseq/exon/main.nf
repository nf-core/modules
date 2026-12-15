// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEXSEQ_EXON {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Set<Path>,
        gff: Path,
        contrast_variable: String,
        reference: String,
        target: String,
        dexseq_exon_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs counts, 'counts/*'
    stageAs file("${moduleDir}/scripts/dexseq_exon.R", checkIfExists: true), 'dexseq_exon.R'

    output:
    record(
        id: id,
        results: file("*.dexseq.results.tsv"),
        gene_qvalues: file("*.dexseq.gene_qvalues.tsv"),
        dataset_rds: file("*.dexseq.dataset.rds"),
        results_rds: file("*.dexseq.results.rds"),
        gene_qvalues_rds: file("*.dexseq.gene_qvalues.rds"),
        plots: file("*.dexseq.plots.pdf", optional: true),
        model: file("*.dexseq.model.txt"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./dexseq_exon.R \\
        '${prefix}' \\
        '${samplesheet.name}' \\
        '${gff.name}' \\
        '${contrast_variable}' \\
        '${reference}' \\
        '${target}' \\
        '${task.cpus}' \\
        '${dexseq_exon_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dexseq.results.tsv
    touch ${prefix}.dexseq.gene_qvalues.tsv
    touch ${prefix}.dexseq.dataset.rds
    touch ${prefix}.dexseq.results.rds
    touch ${prefix}.dexseq.gene_qvalues.rds
    touch ${prefix}.dexseq.plots.pdf
    touch ${prefix}.dexseq.model.txt
    touch ${prefix}.R_sessionInfo.log
    """
}
