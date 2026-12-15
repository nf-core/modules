// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_BEDGRAPHTOBIGWIG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedgraph: Path,
        sizes: Path,
        ucsc_bedgraphtobigwig_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigwig: file("*.bigWig"),
    )

    script:
    def args = ucsc_bedgraphtobigwig_args ?: ''
    def prefix = output_prefix ?: id
    """
    bedGraphToBigWig \\
        ${args} \\
        ${bedgraph} \\
        ${sizes} \\
        ${prefix}.bigWig
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bigWig
    """
}
