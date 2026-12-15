// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_MULTIBAMSUMMARY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: Set<Path>,
        labels: List<String>?,
        blacklist: Path?,
        deeptools_multibamsummary_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*.npz"),
    )

    script:
    def args = deeptools_multibamsummary_args ?: ''
    def prefix = output_prefix ?: "all_bam"
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def label = labels ? "--labels ${labels.join(' ')}" : ''
    """
    multiBamSummary bins \\
        ${args} \\
        ${label} \\
        --bamfiles ${bams.join(' ')} \\
        --numberOfProcessors ${task.cpus} \\
        --outFileName ${prefix}.bamSummary.npz \\
        ${blacklist_cmd}
    """

    stub:
    def prefix = output_prefix ?: "all_bam"
    """
    touch ${prefix}.bamSummary.npz
    """
}
