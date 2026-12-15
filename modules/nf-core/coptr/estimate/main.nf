// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COPTR_ESTIMATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pkl: Set<Path>,
        coptr_estimate_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs pkl, 'coverage_maps/*'

    output:
    record(
        id: id,
        ptr: file("*.csv"),
    )

    script:
    def args = coptr_estimate_args ?: ''
    def prefix = output_prefix ?: id
    """
    coptr \\
        estimate \\
        ${args} \\
        coverage_maps/ \\
        ${prefix}.csv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    """
}
