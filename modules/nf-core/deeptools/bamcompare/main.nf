// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

// This module was written employing Seqera AI (https://seqera.io/ask-ai/chat-v2)
process DEEPTOOLS_BAMCOMPARE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam1: Path,
        bai1: Path,
        bam2: Path,
        bai2: Path,
        blacklist: Path?,
        deeptools_bamcompare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigwig: file("*.bigWig", optional: true),
        bedgraph: file("*.bedgraph", optional: true),
    )

    script:
    def args = deeptools_bamcompare_args ?: ''
    def prefix = output_prefix ?: id
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""

    // Determine output format from args or default to bigwig
    def format = args.contains('--outFileFormat bedgraph') ? 'bedgraph' : 'bigWig'
    def output_file = "${prefix}.${format}"

    """
    bamCompare \\
        --bamfile1 ${bam1} \\
        --bamfile2 ${bam2} \\
        --outFileName ${output_file} \\
        --numberOfProcessors ${task.cpus} \\
        ${args} \\
        ${blacklist_cmd}
    """

    stub:
    def args = deeptools_bamcompare_args ?: ''
    def prefix = output_prefix ?: id
    def format = args.contains('--outFileFormat bedgraph') ? 'bedgraph' : 'bigWig'
    def output_file = "${prefix}.${format}"

    """
    touch ${output_file}
    """
}
