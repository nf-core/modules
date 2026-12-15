// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_BED12CODONPOSITIONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed12: Path,
        custom_bed12codonpositions_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/bed12codonpositions.py", checkIfExists: true), 'bed12codonpositions.py'

    output:
    record(
        id: id,
        bed: file("${prefix}.bed"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./bed12codonpositions.py '${bed12.name}' '${prefix}' '${custom_bed12codonpositions_args ?: ''}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
