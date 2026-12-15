// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCDBLFINDER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        scdblfinder_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/scdblfinder.R", checkIfExists: true), 'scdblfinder.R'

    output:
    record(
        id: id,
        h5ad: file("${prefix}.h5ad"),
        predictions: file("${prefix}.predictions.csv"),
        scores: file("${prefix}.scores.csv"),
    )

    script:
    def args = scdblfinder_args ?: ''
    prefix = output_prefix ?: "${id}_scdblfinder"
    if ("${h5ad}" == "${prefix}.h5ad") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ./scdblfinder.R '${h5ad.name}' '${args}' '${task.cpus}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: "${id}_scdblfinder"
    if ("${h5ad}" == "${prefix}.h5ad") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.h5ad
    touch ${prefix}.predictions.csv
    touch ${prefix}.scores.csv
    """
}
