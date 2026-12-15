// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_BIGWIGCOMPARE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigwig1: Path,
        bigwig2: Path,
        blacklist: Path?,
        deeptools_bigwigcompare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.{bigWig,bedgraph}"),
    )

    script:
    def args = deeptools_bigwigcompare_args ?: ""
    def prefix = output_prefix ?: id
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def extension = args.contains("--outFileFormat bedgraph") ? "bedgraph" : "bigWig"

    """
    bigwigCompare \\
        --bigwig1 ${bigwig1} \\
        --bigwig2 ${bigwig2} \\
        --outFileName ${prefix}.${extension} \\
        --numberOfProcessors ${task.cpus} \\
        ${blacklist_cmd} \\
        ${args}
    """

    stub:
    def args = deeptools_bigwigcompare_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--outFileFormat bedgraph") ? "bedgraph" : "bigWig"

    """
    touch ${prefix}.${extension}
    """
}
