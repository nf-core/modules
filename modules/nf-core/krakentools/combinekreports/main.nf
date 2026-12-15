// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENTOOLS_COMBINEKREPORTS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kreports: List<Path>,
        krakentools_combinekreports_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = krakentools_combinekreports_args ?: ''
    def prefix = output_prefix ?: id
    """
    combine_kreports.py \\
        -r ${kreports.join(' ')} \\
        -o ${prefix}.txt \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
