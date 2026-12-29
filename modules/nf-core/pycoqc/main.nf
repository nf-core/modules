// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PYCOQC {
    tag "$summary"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f3/f3f35cc9f5d19f053c4cc9155520c3573d2c975bce96f2bd98ed2802cea21a12/data'
        : 'community.wave.seqera.io/library/pycoqc:2.5.2--dcd14736cd738ef8'}"

    input:
    tuple val(meta), path(summary)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.json"), emit: json
    tuple val("${task.process}"), val('pycoqc'), eval('pycoQC --version 2>&1 | sed "s/^.*pycoQC v//; s/ .*\$//"'), emit: versions_pycoqc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    pycoQC \\
        $args \\
        -f $summary \\
        -o ${prefix}.html \\
        -j ${prefix}.json
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.html
    touch ${prefix}.json
    """
}
