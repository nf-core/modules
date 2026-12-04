// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process COOLER_DUMP {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fc/fc3570be6a06b38cdd60305c397314f6b00cce46affd6279a15dbc3760d43807/data'
        : 'community.wave.seqera.io/library/cooler:0.12.1--247eaac1159e861e'}"

    input:
    tuple val(meta), path(cool), val(resolution)

    output:
    tuple val(meta), path("*.bedpe"), emit: bedpe
    tuple val("${task.process}"), val('cooler'), eval('cooler --version 2>&1 | sed "s/cooler, version //"'), emit: versions_cooler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def suffix = resolution      ? "::/resolutions/$resolution" : ""
    """
    cooler dump \\
        ${args} \\
        -o ${prefix}.bedpe \\
        ${cool}${suffix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bedpe
    """
}
