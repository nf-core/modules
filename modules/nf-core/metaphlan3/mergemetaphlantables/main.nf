// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAPHLAN3_MERGEMETAPHLANTABLES {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        profiles: List<Path>,
        metaphlan3_mergemetaphlantables_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    def args = metaphlan3_mergemetaphlantables_args ?: ''
    prefix = output_prefix ?: id
    def input = profiles.toSorted { profile -> "${profile}" }.join(" ")
    """
    merge_metaphlan_tables.py \\
        ${args} \\
        -o ${prefix}.txt \\
        ${input}

    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
