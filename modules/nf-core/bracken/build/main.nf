// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BRACKEN_BUILD {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6c/6c3c7373e754a8175098483f0f6764a2a88f2bfa8e274c64bc17826eb9ab66e8/data'
        : 'community.wave.seqera.io/library/bracken:3.1p1--7238048d5166bf41'}"

    input:
    tuple val(meta), path(k2d, stageAs: "bracken-database/"), path(map, stageAs: "bracken-database/"), path(library, stageAs: "bracken-database/library/added/"), path(taxonomy, stageAs: "bracken-database/taxonomy/")

    output:
    tuple val(meta), path("bracken-database/", includeInputs: true), emit: db
    tuple val(meta), path("bracken-database/database*", includeInputs: true), path("bracken-database/*k2d", includeInputs: true), path("bracken-database/*map", includeInputs: true), path("bracken-database/library/added/*", includeInputs: true), path("bracken-database/taxonomy/*", includeInputs: true), emit: db_separated
    tuple val("${task.process}"), val("bracken"), eval("bracken -v | cut -f2 -d'v'"), topic: versions, emit: versions_bracken

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    bracken-build \\
        ${args} \\
        -t ${task.cpus} \\
        -d bracken-database/
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}
    mkdir bracken-database/
    mkdir -p bracken-database/library/added bracken-database/taxonomy
    touch bracken-database/database100mers.kmer_distrib
    touch bracken-database/database100mers.kraken
    touch bracken-database/database.kraken
    touch bracken-database/{hash,opts,tax}.k2d
    touch bracken-database/seqid2taxid.map
    touch bracken-database/library/added/test.fa
    touch bracken-database/taxonomy/{nodes,names}.dmp
    """
}
