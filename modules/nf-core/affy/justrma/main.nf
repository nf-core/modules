// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AFFY_JUSTRMA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        celfiles_dir: Path,
        description: Path?,
        affy_justrma_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/affy_justrma.R", checkIfExists: true), 'affy_justrma.R'

    output:
    record(
        id: id,
        rds: file("*.rds"),
        expression: file("*matrix.tsv"),
        annotation: file("*.annotation.tsv", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./affy_justrma.R '${samplesheet.name}' '${celfiles_dir.name}' '${description?.name ?: ''}' '${affy_justrma_args ?: ''}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_eset.rds
    touch ${prefix}_matrix.tsv
    touch R_sessionInfo.log
    """
}
