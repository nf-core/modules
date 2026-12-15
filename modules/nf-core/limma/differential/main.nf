// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LIMMA_DIFFERENTIAL {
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
        intensities: Path,
        limma_differential_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/limma_de.R", checkIfExists: true), 'limma_de.R'

    output:
    record(
        id: id,
        results: file("*.limma.results.tsv"),
        md_plot: file("*.limma.mean_difference.png"),
        rdata: file("*.MArrayLM.limma.rds"),
        model: file("*.limma.model.txt"),
        session_info: file("*.R_sessionInfo.log"),
        normalised_counts: file("*.normalised_counts.tsv", optional: true),
    )

    script:
    def args = limma_differential_args ?: ''
    """
    ./limma_de.R '${output_prefix ?: id}' '${intensities.name}' '${samplesheet.name}' '${contrast_variable ?: ''}' '${reference ?: ''}' '${target ?: ''}' '${formula ?: ''}' '${comparison ?: ''}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.limma.results.tsv
    touch ${prefix}.limma.mean_difference.png
    touch ${prefix}.MArrayLM.limma.rds
    touch ${prefix}.normalised_counts.tsv
    touch ${prefix}.limma.model.txt
    touch ${prefix}.R_sessionInfo.log
    """
}
