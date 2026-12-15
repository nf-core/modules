// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_SELECTPERIODICOFFSETS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bayes_factors: Path,
        rpbp_selectperiodicoffsets_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        periodic: file("${prefix}.csv.gz"),
    )

    script:
    def args = rpbp_selectperiodicoffsets_args ?: ''
    prefix = output_prefix ?: "${id}.offsets"
    """
    select-periodic-offsets \\
        ${bayes_factors} \\
        ${prefix}.csv.gz \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.offsets"
    """
    echo "" | gzip > ${prefix}.csv.gz
    """
}
