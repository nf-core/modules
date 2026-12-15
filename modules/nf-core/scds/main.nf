// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCDS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rds: Path,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/scds.R", checkIfExists: true), 'scds.R'

    output:
    record(
        id: id,
        rds: file("*.rds"),
        predictions: file("*.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    if ("${rds}" == "${prefix}.rds") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ./scds.R '${rds.name}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${rds}" == "${prefix}.rds") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.rds
    touch ${prefix}.csv
    """
}
