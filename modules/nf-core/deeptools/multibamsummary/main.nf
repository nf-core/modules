// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DEEPTOOLS_MULTIBAMSUMMARY {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/40/40427f154ca4ef626d977183e1aa66094a9a612266af67b79cf68cf9bd929a4d/data'
        : 'community.wave.seqera.io/library/deeptools:4.1.0--234fa5855b55be1e'}"

    input:
    tuple val(meta) , path(bams)    , path(bais), val(labels)
    tuple val(meta2), path(blacklist)

    output:
    tuple val(meta), path("*.npz"), emit: matrix
    tuple val("${task.process}"), val('deeptools'), eval('multiBamSummary --version | sed "s/multiBamSummary //g"') , emit: versions_deeptools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "all_bam"
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def label  = labels ? "--labels ${labels.join(' ')}" : ''
    """
    multiBamSummary bins \\
        $args \\
        $label \\
        --bamfiles ${bams.join(' ')} \\
        --numberOfProcessors $task.cpus \\
        --outFileName ${prefix}.bamSummary.npz \\
        $blacklist_cmd
    """

    stub:
    def prefix = task.ext.prefix ?: "all_bam"
    """
    touch ${prefix}.bamSummary.npz
    """
}
