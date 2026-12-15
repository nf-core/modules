// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COGAPS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        cogaps_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/cogaps.R", checkIfExists: true), 'cogaps.R'

    output:
    record(
        id: id,
        rds: file("*.cogaps.rds"),
        feature_loadings: file("*.feature_loadings.csv"),
        sample_factors: file("*.sample_factors.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = cogaps_args ?: ''
    """
    ./cogaps.R '${matrix.name}' '${prefix}' '${args}' '${task.cpus}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cogaps.rds
    touch ${prefix}.feature_loadings.csv
    touch ${prefix}.sample_factors.csv
    """
}
