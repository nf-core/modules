// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process POLYPOLISH_POLISH {

    tag "$meta.id"
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b6/b64c0c42295a8531abf5e0517a401e207bcd38dac360c72598c05035b61f74c2/data'
        : 'community.wave.seqera.io/library/polypolish:0.7.1--c404c6030782a7d5'}"

    input:
    tuple val(meta), path(fasta)
    tuple val(meta2), path(sam)
    val save_debug

    output:
    tuple val(meta), path("*.fasta"), emit: fasta
    tuple val(meta), path("*.txt")  , emit: debug, optional: true
    tuple val("${task.process}"), val('polypolish'), eval("polypolish polish --version |& sed '1!d;s/Polypolish-polish //'"), emit: versions_polypolish, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${fasta}" == "${prefix}.fasta") error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    def debug_mode = save_debug ? "--debug ${prefix}.txt" : ''

    """
    polypolish \\
        polish \\
        ${args} \\
        ${debug_mode} \\
        ${fasta} \\
        ${sam} > ${prefix}.fasta
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_polished.fasta
    """
}
