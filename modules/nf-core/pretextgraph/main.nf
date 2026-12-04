// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PRETEXTGRAPH {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4b68907cb42c4498bb0e554783ea4ad9848fc7431918a3c13a78a414996578d/data'
        : 'community.wave.seqera.io/library/pretextgraph:0.1.0--3bd0bd628844c3f6'}"

    input:
    tuple val(meta), path(pretext), path(bedgraph), val(graph_name)

    output:
    tuple val(meta), path("*.pretext"), emit: pretext
    tuple val("${task.process}"), val('PretextGraph'), eval('PretextGraph 2>&1 | sed "/Version/!d; s/.*Version //"'), emit: versions_pretextgraph, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}_${graph_name}"
    if ("${prefix}.pretext" == "${pretext}") error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    """
    zcat -f "${bedgraph}" | PretextGraph \\
        ${args} \\
        -i "${pretext}" \\
        -n "${graph_name}" \\
        -o "${prefix}.pretext"
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}_${graph_name}"
    if ("${prefix}.pretext" == "${pretext}") error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    """
    touch "${prefix}.pretext"
    """
}
