// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_MULTIBIGWIGSUMMARY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigwigs: List<Path>,
        labels: List<String>?,
        blacklist: Path?,
        deeptools_multibigwigsummary_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*.npz"),
    )

    script:
    def args = deeptools_multibigwigsummary_args ?: ''
    def prefix = output_prefix ?: "all_bigwig"
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def label = labels ? "--labels ${labels.join(' ')}" : ''
    """
    multiBigwigSummary bins \\
        ${args} \\
        ${label} \\
        --bwfiles ${bigwigs.join(' ')} \\
        --numberOfProcessors ${task.cpus} \\
        --outFileName ${prefix}.bigwigSummary.npz \\
        ${blacklist_cmd}
    """

    stub:
    def prefix = output_prefix ?: "all_bigwig"
    """
    touch ${prefix}.bigwigSummary.npz
    """
}
