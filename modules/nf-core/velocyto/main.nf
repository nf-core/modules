// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process VELOCYTO {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/90/9036097e9038525d03fd850ca7f2625e44a2c80ba5b3919c633fec75c03926bd/data'
        : 'community.wave.seqera.io/library/velocyto.py_numpy_groupies:b02835dc01d8466b'}"

    stageInMode 'copy'

    input:
    tuple val(meta), path(barcodes), path(bam), path(sorted_bam)
    path gtf

    output:
    tuple val(meta), path("*.loom"), path("*.velocyto.log"), emit: loom
    tuple val("${task.process}"), val('velocyto'), eval("velocyto --version | sed 's/^.*version //'"), topic: versions, emit: versions_velocyto

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    velocyto run \\
        ${args} \\
        -e ${meta.id} \\
        -b ${barcodes} \\
        -o . \\
        ${bam} ${gtf} > ${prefix}.velocyto.log
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.loom
    touch ${prefix}.velocyto.log
    """
}
