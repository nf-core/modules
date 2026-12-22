// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEROBA_RUN {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e2/e222fdcefacba7fcfa7b313eb25d6eb635af4b43cb8f2888cad8c2d800d618bb/data'
        : 'community.wave.seqera.io/library/seroba_setuptools:8e4ce4260d678f82'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${prefix}/${prefix}.tsv")                              , emit: tsv
    tuple val(meta), path("${prefix}/detailed_serogroup_info.txt"), optional: true , emit: txt
    tuple val("${task.process}"), val('seroba'), eval('seroba version'), emit: versions_seroba, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    seroba \\
        runSerotyping \\
        $reads \\
        $prefix \\
        $args

    # Avoid name collisions
    mv ${prefix}/pred.tsv ${prefix}/${prefix}.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.tsv
    """
}
