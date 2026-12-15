// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEAFCUTTER_DIFFERENTIALSPLICING {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        counts: Path,
        groups: Path,
        exons: Path?,
        leafcutter_differentialsplicing_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cluster_significance: file("*_cluster_significance.txt"),
        effect_sizes: file("*_effect_sizes.txt"),
    )

    script:
    def args = leafcutter_differentialsplicing_args ?: ''
    def prefix = output_prefix ?: id
    def exon_file = exons ? "--exon_file ${exons}" : ''
    """
    export USER="\${USER:-nobody}"
    export PYTHONHASHSEED=0

    leafcutter-ds \\
        ${counts} \\
        ${groups} \\
        --output_prefix ${prefix} \\
        --num_threads ${task.cpus} \\
        ${exon_file} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_cluster_significance.txt
    touch ${prefix}_effect_sizes.txt
    """
}
