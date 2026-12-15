// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROPR_GREA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        adjacency: Path,
        gmt: Path,
        propr_grea_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/grea.R", checkIfExists: true), 'grea.R'

    output:
    record(
        id: id,
        results: file("*.grea.tsv"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def args = propr_grea_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./grea.R '${prefix}' '${adjacency.name}' '${gmt.name}' '${task.cpus}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.grea.tsv
    touch ${prefix}.R_sessionInfo.log
    """
}
