// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BRACKEN_COMBINEBRACKENOUTPUTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Set<Path>,
        bracken_combinebrackenoutputs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    prefix = output_prefix ?: id
    def files = input.collect { f -> "\"${f}\"" }.join(' ')
    """
    combine_bracken_outputs.py \\
        ${bracken_combinebrackenoutputs_args ?: ''} \\
        --files ${files} \\
        -o "${prefix}.txt"
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.txt"
    """
}
