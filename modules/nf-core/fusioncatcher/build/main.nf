// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FUSIONCATCHER_BUILD {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/71/711b2072dfa52b6efec249ee558b5ba1f9c50a917085d2773bf1b2cd55307e77/data'
        : 'community.wave.seqera.io/library/fusioncatcher:1.33--243ae22973f4f72e'}"

    input:
    val(meta)

    output:
    tuple val(meta), path("${prefix}"), emit: reference
    tuple val("${task.process}"), val('fusioncatcher'), eval("fusioncatcher --version |& sed 's/.* //'"), topic: versions, emit: versions_fusioncatcher

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    fusioncatcher-build \\
        ${args} \\
        --output=${prefix} \\
        --threads=${task.cpus}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    """
}
