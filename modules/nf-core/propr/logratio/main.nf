// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROPR_LOGRATIO {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count: Path,
        propr_logratio_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/logratio.R", checkIfExists: true), 'logratio.R'

    output:
    record(
        id: id,
        logratio: file("*.logratio.tsv"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./logratio.R '${count.name}' '${prefix}' '${propr_logratio_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.logratio.tsv
    touch ${prefix}.R_sessionInfo.log
    """
}
