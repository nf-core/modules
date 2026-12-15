// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BFF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hto_matrix: Path,
        methods: String,
        preprocessing: String,
        bff_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/bff.R", checkIfExists: true), 'bff.R'

    output:
    record(
        id: id,
        assignment: file("*_assignment_bff.csv"),
        metrics: file("*_metrics_bff.csv"),
        params: file("*_params_bff.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = bff_args ?: ''
    """
    ./bff.R '${hto_matrix.name}' '${methods}' '${preprocessing}' '${prefix}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_assignment_bff.csv
    touch ${prefix}_metrics_bff.csv
    touch ${prefix}_params_bff.csv
    """
}
