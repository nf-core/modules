// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NACHO_NORMALIZE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rcc_files: List<Path>,
        sample_sheet: Path,
        nacho_normalize_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs rcc_files, 'input/*'
    stageAs file("${moduleDir}/scripts/nacho_norm.R", checkIfExists: true), 'nacho_norm.R'

    output:
    record(
        id: id,
        normalized_counts: file("${prefix}.tsv"),
        normalized_counts_wo_HK: file("${prefix}_wo_HKnorm.tsv"),
    )

    script:
    def args = nacho_normalize_args ?: ''
    prefix = output_prefix ?: id
    """
    ./nacho_norm.R '${prefix}' '${sample_sheet.name}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}_wo_HKnorm.tsv
    """
}
