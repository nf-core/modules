// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_MATRIXFILTER {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        abundance: Path,
        samplesheet: Path?,
        custom_matrixfilter_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/matrixfilter.R", checkIfExists: true), 'matrixfilter.R'

    output:
    record(
        id: id,
        filtered: file("*.filtered.tsv"),
        tests: file("*.tests.tsv"),
        thresholds: file("*.thresholds.tsv"),
        session_info: file("*R_sessionInfo.log"),
    )

    script:
    def args = custom_matrixfilter_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./matrixfilter.R '${abundance.name}' '${samplesheet?.name ?: ''}' '${args}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.filtered.tsv
    touch ${prefix}.tests.tsv
    touch ${prefix}.thresholds.tsv
    touch ${prefix}.R_sessionInfo.log
    """
}
