// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process XBQSR_APPLY {
    tag "${meta.id}"
    label 'process_high'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ad/adfc808f56af544d4b85395f51f063ceb16754cde3b9d248640faf648ae37fe6/data'
        : 'community.wave.seqera.io/library/xbqsr:1.0.0--3e083d50874aa15d'}"

    input:
    tuple val(meta), path(input), path(input_index), path(table)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val("${task.process}"), val('xbqsr'), eval("bqsr --version | sed 's/bqsr //'"), topic: versions, emit: versions_xbqsr

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.recal"
    if ("${input}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    export HOME=\$PWD
    export XDG_DATA_HOME=\$PWD/.cache

    bqsr apply \\
        --bam-in ${input} \\
        --bam-out ${prefix}.bam \\
        --recal ${table} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.recal"
    """
    touch ${prefix}.bam
    """
}
