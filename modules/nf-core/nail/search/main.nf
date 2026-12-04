// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process NAIL_SEARCH {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b9/b939db37398e3f56eec6437c8fb74b1752f85aa6be414935305515122a85ea8d/data'
        : 'community.wave.seqera.io/library/nail:0.8.0--a88185da4be0e0a2'}"

    input:
    tuple val(meta) , path(query)
    tuple val(meta2), path(target)
    val write_align

    output:
    tuple val(meta), path("${prefix}.txt"), emit: output
    tuple val(meta), path("${prefix}.tbl"), emit: target_summary
    tuple val(meta), path("${prefix}.ali"), emit: alignments, optional: true
    tuple val("${task.process}"), val('nail'), eval("nail --version 2>&1 | sed 's/^.*nail //'"), emit: versions_nail, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    prefix    = task.ext.prefix ?: "${meta.id}"
    alignment = write_align ? "--ali-out ${prefix}.ali" : '' // no def here due to current Nextflow bug; cause: Variable `prefix` already defined in the process scope
    """
    nail search \\
        ${args} \\
        -t ${task.cpus} \\
        ${alignment} \\
        --tbl-out ${prefix}.tbl \\
        ${query} \\
        ${target} > ${prefix}.txt
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt
    touch ${prefix}.tbl
    ${write_align ? "touch ${prefix}.ali" : ''}
    """
}
