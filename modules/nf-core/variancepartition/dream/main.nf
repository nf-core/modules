// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARIANCEPARTITION_DREAM {
    tag id
    label 'process_high'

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
        variancepartition_dream_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/dream.R", checkIfExists: true), 'dream.R'

    output:
    record(
        id: id,
        results: file("*.dream.results.tsv"),
        model: file("*.dream.model.txt"),
        normalised_counts: file("*.normalised_counts.tsv", optional: true),
    )

    script:
    def args = variancepartition_dream_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./dream.R '${prefix}' '${counts.name}' '${samplesheet.name}' '${contrast_variable ?: ''}' '${reference ?: ''}' '${target ?: ''}' '${comparison ?: ''}' '${task.cpus}' '${formula ?: ''}' '${args}'
    """

    stub:
    """
    touch "${id}.dream.results.tsv"
    touch "${id}.dream.model.txt"
    """
}
