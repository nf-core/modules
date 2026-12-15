// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_ORFNORMALISE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        orfs_table: Path,
        gtf: Path?,
        orf_labels: Path?,
        caller: String,
        custom_orfnormalise_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/orfnormalise.py", checkIfExists: true), 'orfnormalise.py'

    output:
    record(
        id: id,
        bed12: file("${prefix}.bed12"),
        tsv: file("${prefix}.tsv"),
    )

    script:
    prefix = output_prefix ?: "${id}.normalised"
    def sample_id = id ?: 'unknown'
    def args = custom_orfnormalise_args ?: ''
    """
    ./orfnormalise.py \\
        '${caller}' \\
        '${orfs_table.name}' \\
        '${gtf?.name ?: ''}' \\
        '${orf_labels?.name ?: ''}' \\
        '${sample_id}' \\
        '${prefix}' \\
        '${args}'
    """

    stub:
    prefix = output_prefix ?: "${id}.normalised"
    """
    touch ${prefix}.bed12
    touch ${prefix}.tsv
    """
}
