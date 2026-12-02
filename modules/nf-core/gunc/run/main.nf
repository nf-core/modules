// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GUNC_RUN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/61/6117573e2cd82b8ef8415f0ba201e5becbe1a4c9f1e347cc88e91673062908eb/data'
        : 'community.wave.seqera.io/library/gunc:1.1.1--bb2d7e39b36a0ee2'}"

    input:
    tuple val(meta), path(fasta_files, stageAs: 'input_files/*')
    path db

    output:
    tuple val(meta), path("*maxCSS_level.tsv")                , emit: maxcss_level_tsv
    tuple val(meta), path("*all_levels.tsv")  , optional: true, emit: all_levels_tsv
    tuple val("${task.process}"), val('gunc'), eval('gunc --version'), emit: versions_gunc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    ls input_files/* > input_files.txt
    gunc \\
        run \\
        --input_file input_files.txt \\
        --db_file ${db} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    touch maxCSS_level.tsv all_levels.tsv
    """
}
