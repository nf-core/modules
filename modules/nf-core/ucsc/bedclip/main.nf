// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_BEDCLIP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedgraph: Path,
        sizes: Path,
        ucsc_bedclip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedgraph: file("*.bedGraph"),
    )

    script:
    def args = ucsc_bedclip_args ?: ''
    def prefix = output_prefix ?: id
    """
    bedClip \\
        ${args} \\
        ${bedgraph} \\
        ${sizes} \\
        ${prefix}.bedGraph
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bedGraph
    """
}
