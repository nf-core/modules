// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process INSITUGAME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a1/a1de3004e0a7ef396e7027f55c76becb4669e1ae50ade3c7e1a31d7b3c77701e/data'
        : 'community.wave.seqera.io/library/insitugame:1.0.8--cdd0c2d977b3dadc'}"

    input:
    tuple val(meta), path(spatial_data)

    output:
    tuple val(meta), path("${prefix}_results.json"), emit: results
    tuple val(meta), path("${prefix}_tables.csv"), emit: tables
    tuple val("${task.process}"), val('insitugame'), eval("python -c \"import importlib.metadata; print(importlib.metadata.version('insitugame'))\""), topic: versions, emit: versions_insitugame

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    insitugame \\
        ${args} \\
        --input "${spatial_data}" \\
        --output-prefix "${prefix}"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}_results.json"
    touch "${prefix}_tables.csv"
    """
}
