// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEQKIT_TAB2FX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c854c28b0f0a7a895f283f230367875922689c9b20fa1bca5474bc9999e56ff2/data'
        : 'community.wave.seqera.io/library/seqkit:2.14.0--fe9cf2addeefb114'}"

    input:
    tuple val(meta), path(text)
    val out_ext

    output:
    tuple val(meta), path("*.f*"), emit: fastx
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/^.*v//'"), emit: versions_seqkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def suffix = out_ext ?: "fa.zst"
    """
    seqkit \\
        tab2fx \\
        ${args} \\
        --threads ${task.cpus} \\
        ${text} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def suffix = out_ext ?: "fa.zst"
    """
    echo ${args}

    touch ${prefix}.${suffix}
    """
}
