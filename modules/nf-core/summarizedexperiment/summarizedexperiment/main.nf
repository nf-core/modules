// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix_files: List<Path>,
        rowdata: Path?,
        coldata: Path?,
        summarizedexperiment_summarizedexperiment_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/summarizedexperiment.r", checkIfExists: true), 'summarizedexperiment.r'

    output:
    record(
        id: id,
        rds: file("*.rds"),
        log: file("*.R_sessionInfo.log"),
    )

    script:
    def args = summarizedexperiment_summarizedexperiment_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./summarizedexperiment.r '${args}' '${matrix_files.join(' ')}' '${rowdata?.name ?: ''}' '${coldata?.name ?: ''}' '${prefix}'
    """

    stub:
    """
    touch ${id}.SummarizedExperiment.rds
    touch ${id}.R_sessionInfo.log
    """
}
