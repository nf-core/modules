// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_AGGBW {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigwig: Path,
        intervals: Path,
        finaletoolkit_aggbw_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("${prefix}.wig"),
    )

    script:
    def args = finaletoolkit_aggbw_args ?: ''
    prefix = output_prefix ?: "${id}_agg"
    """
    export MPLCONFIGDIR=.

    finaletoolkit \\
        agg-bw \\
        ${bigwig} \\
        ${intervals} \\
        ${args} \\
        -o "${prefix}.wig"
    """

    stub:
    def args = finaletoolkit_aggbw_args ?: ''
    prefix = output_prefix ?: "${id}_agg"
    """
    echo ${args}

    touch "${prefix}.wig"
    """
}
