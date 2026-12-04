// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DSSP_MKDSSP {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a957a66a513a673d9ad12ec3b486efaeb712be81f77d15abce645c4a35f3ca35/data'
        : 'community.wave.seqera.io/library/dssp:4.6.1--93a38db73a99496b'}"

    input:
    tuple val(meta), path(pdb)
    val(format)

    output:
    tuple val(meta), path("*.{dssp,mmcif}"), emit: dssp
    tuple val("${task.process}"), val("dssp"), eval("mkdssp --version | sed -n 's/^mkdssp version //p'"), emit:versions_dssp, topic:versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdssp \\
        $args \\
        --output-format=${format} \\
        ${pdb} \\
        ${prefix}.${format}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.${format}
    """
}
