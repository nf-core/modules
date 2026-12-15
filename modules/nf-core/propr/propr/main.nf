// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROPR_PROPR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count: Path,
        propr_propr_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/propr.R", checkIfExists: true), 'propr.R'

    output:
    record(
        id: id,
        propr: file("*.propr.rds"),
        matrix: file("*.propr.tsv"),
        fdr: file("*.fdr.tsv", optional: true),
        adj: file("*.adj.csv", optional: true),
        warnings: file("*.warnings.log"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./propr.R '${count.name}' '${prefix}' '${task.cpus}' '${propr_propr_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.propr.rds
    touch ${prefix}.propr.tsv
    touch ${prefix}.fdr.tsv
    touch ${prefix}.adj.csv
    touch ${prefix}.warnings.log
    touch ${prefix}.R_sessionInfo.log
    """
}
