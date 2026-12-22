// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MAPAD_INDEX {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c1/c1592b426c653c7f2d308db307d9e2535e5983028a383eb8033f521042fce6de/data'
        : 'community.wave.seqera.io/library/mapad:0.45.0--a0f3ed068a7e9b78'}"

    input:
    tuple val(meta), path(fasta, stageAs: "mapad/*")

    output:
    tuple val(meta), path("mapad/"), emit: index
    tuple val("${task.process}"), val("mapad"), eval("mapad --version | sed 's/^mapAD //'"), topic: versions, emit: versions_mapad

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    mapad \\
        index \\
        ${args} \\
        --reference ${fasta} \\
        --threads ${task.cpus}
    """

    stub:
    """
    touch ${fasta}.{tbw,tle,toc,tos,tpi,trt,tsa}
    """
}
