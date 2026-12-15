// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEXSEQ_DTU {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Path,
        contrast_variable: String,
        reference: String,
        target: String,
        dexseq_dtu_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/dexseq_dtu.R", checkIfExists: true), 'dexseq_dtu.R'

    output:
    record(
        id: id,
        results: file("*.dexseq.results.tsv"),
        gene_qvalues: file("*.dexseq.gene_qvalues.tsv"),
        dataset_rds: file("*.dexseq.dataset.rds"),
        results_rds: file("*.dexseq.results.rds"),
        gene_qvalues_rds: file("*.dexseq.gene_qvalues.rds"),
        model: file("*.dexseq.model.txt"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./dexseq_dtu.R \\
        '${prefix}' \\
        '${samplesheet.name}' \\
        '${counts.name}' \\
        '${contrast_variable}' \\
        '${reference}' \\
        '${target}' \\
        '${task.cpus}' \\
        '${dexseq_dtu_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dexseq.results.tsv
    touch ${prefix}.dexseq.gene_qvalues.tsv
    touch ${prefix}.dexseq.dataset.rds
    touch ${prefix}.dexseq.results.rds
    touch ${prefix}.dexseq.gene_qvalues.rds
    touch ${prefix}.dexseq.model.txt
    touch ${prefix}.R_sessionInfo.log
    """
}
