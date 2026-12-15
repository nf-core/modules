// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_WIGTOBIGWIG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        wig: Path,
        sizes: Path,
        ucsc_wigtobigwig_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bw: file("${prefix}.bw"),
    )

    script:
    def args = ucsc_wigtobigwig_args ?: ''
    prefix = output_prefix ?: id
    """
    wigToBigWig \\
        ${args} \\
        ${wig} \\
        ${sizes} \\
        ${prefix}.bw
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bw
    """
}
