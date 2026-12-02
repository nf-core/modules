// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GUNC_MERGECHECKM {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/61/6117573e2cd82b8ef8415f0ba201e5becbe1a4c9f1e347cc88e91673062908eb/data'
        : 'community.wave.seqera.io/library/gunc:1.1.1--bb2d7e39b36a0ee2'}"

    input:
    tuple val(meta), path(gunc_file), path(checkm_file)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('gunc'), eval('gunc --version'), emit: versions_gunc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    gunc \\
        merge_checkm \\
        ${args} \\
        -g ${gunc_file} \\
        -c ${checkm_file} \\
        -o .
    """

    stub:
    """
    touch gunc_merge_checkm.tsv
    """
}
