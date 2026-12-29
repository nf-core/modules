// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HTSEQ_COUNT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b1/b1a02d33b19b29fe952ae69ac9a6730220e367f146507cec1b4810402cc0b66d/data'
        : 'community.wave.seqera.io/library/htseq:2.0.3--43efdb561d689341'}"

    input:
    tuple val(meta), path(input), path(index)
    tuple val(meta2), path(gtf)

    output:
    tuple val(meta), path("*.txt"), emit: txt
    tuple val("${task.process}"), val('htseq'), eval("htseq-count --version"), emit: versions_htseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    htseq-count \\
        ${input} \\
        ${gtf} \\
        ${args} \\
        > ${prefix}.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt
    """
}
