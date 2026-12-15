// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_GETPERIODICLENGTHSOFFSETS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        periodic_offsets: Path,
        rpbp_getperiodiclengthsoffsets_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/get_periodic_lengths_and_offsets.py", checkIfExists: true), 'get_periodic_lengths_and_offsets.py'

    output:
    record(
        id: id,
        lengths_offsets: file("${prefix}.tsv"),
    )

    script:
    def args = rpbp_getperiodiclengthsoffsets_args ?: ''
    prefix = output_prefix ?: "${id}.lengths-offsets"
    """
    ./get_periodic_lengths_and_offsets.py '${prefix}' '${periodic_offsets.name}' '${args}'
    """

    stub:
    prefix = output_prefix ?: "${id}.lengths-offsets"
    """
    touch ${prefix}.tsv
    """
}
