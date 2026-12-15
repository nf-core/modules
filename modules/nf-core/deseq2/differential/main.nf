// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DESEQ2_DIFFERENTIAL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contrast_variable: String?,
        reference: String?,
        target: String?,
        formula: String?,
        comparison: String?,
        samplesheet: Path,
        counts: Path,
        control_genes_file: Path?,
        transcript_lengths_file: Path?,
        deseq2_differential_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/deseq2_differential.R", checkIfExists: true), 'deseq2_differential.R'

    output:
    record(
        id: id,
        results: file("*.deseq2.results.tsv"),
        dispersion_plot_png: file("*.deseq2.dispersion.png"),
        dispersion_plot_pdf: file("*.deseq2.dispersion.pdf"),
        rdata: file("*.dds.rld.rds"),
        size_factors: file("*.deseq2.sizefactors.tsv"),
        normalised_counts: file("*.normalised_counts.tsv"),
        rlog_counts: file("*.rlog.tsv", optional: true),
        vst_counts: file("*.vst.tsv", optional: true),
        model: file("*.deseq2.model.txt"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def args = deseq2_differential_args ?: ''
    def prefix = output_prefix ?: id
    def control_genes = control_genes_file?.name ?: ''
    def transcript_lengths = transcript_lengths_file?.name ?: ''
    """
    ./deseq2_differential.R '${prefix}' '${counts.name}' '${samplesheet.name}' '${contrast_variable ?: ''}' '${reference ?: ''}' '${target ?: ''}' '${comparison ?: ''}' '${formula ?: ''}' '${control_genes}' '${transcript_lengths}' '${args}'
    """

    stub:
    """
    touch ${id}.deseq2.results.tsv
    touch ${id}.deseq2.dispersion.png
    touch ${id}.deseq2.dispersion.pdf
    touch ${id}.dds.rld.rds
    touch ${id}.deseq2.sizefactors.tsv
    touch ${id}.normalised_counts.tsv
    touch ${id}.rlog.tsv
    touch ${id}.deseq2.model.txt
    touch ${id}.R_sessionInfo.log
    """
}
