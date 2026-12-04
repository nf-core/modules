// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SKANI_SKETCH {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e9/e9f0ce2951335855b85859c586050977c7bf1a7554a78c4d9b02e974a0364195/data'
        : 'community.wave.seqera.io/library/skani:0.4.0--c29803e78c0af1b5'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${prefix}")                 , emit: sketch_dir
    tuple val(meta), path("${prefix}/${fasta}.sketch") , emit: sketch
    tuple val(meta), path("${prefix}/markers.bin")     , emit: markers
    tuple val("${task.process}"), val('skani'), eval('skani --version 2>&1 | sed "s/^.*skani //"'), emit: versions_skani, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    skani \\
        sketch \\
            ${fasta} \\
            -o ${prefix} \\
            -t ${task.cpus} \\
            ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${fasta}.sketch
    touch ${prefix}/markers.bin
    """
}
