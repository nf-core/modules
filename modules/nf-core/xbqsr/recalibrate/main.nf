// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process XBQSR_RECALIBRATE {
    tag "${meta.id}"
    label 'process_high'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ad/adfc808f56af544d4b85395f51f063ceb16754cde3b9d248640faf648ae37fe6/data'
        : 'community.wave.seqera.io/library/xbqsr:1.0.0--3e083d50874aa15d'}"

    input:
    tuple val(meta), path(input), path(input_index)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(known_sites)

    output:
    tuple val(meta), path("*.table"), emit: table
    tuple val("${task.process}"), val('xbqsr'), eval("bqsr --version | sed 's/bqsr //'"), topic: versions, emit: versions_xbqsr

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def sites  = known_sites instanceof List ? known_sites.join(',') : "${known_sites}"
    """
    export HOME=\$PWD
    export XDG_DATA_HOME=\$PWD/.cache

    bqsr recalibrate \\
        --bam-in ${input} \\
        --recal-out ${prefix}.table \\
        --ref ${fasta} \\
        --known-sites ${sites} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.table
    """
}
