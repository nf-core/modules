// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process COOLTOOLS_EIGSCIS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/22/22df933829526c102f78a99df36896c1eae01fc6d8cb28ef87ce8c4707e3e917/data'
        : 'community.wave.seqera.io/library/cooler_cooltools:51f58a340f6f797f'}"

    input:
    tuple val(meta), path(cool)
    path(bed)

    output:
    tuple val(meta), path("*compartment*"), emit:result
    tuple val(meta), path("*.bw"), emit: bigwig, optional: true
    tuple val("${task.process}"), val('cooltools'), eval("cooltools --version | sed -n 's/cooltools, version //p'"), topic: versions, emit: versions_cooltools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def phasing_track = bed ? "--phasing-track ${bed}" : ""

    """
    cooltools \\
        eigs-cis ${args} \\
        $phasing_track \\
        -o ${prefix}_compartments.bed ${cool}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_compartments.bed
    """

}
