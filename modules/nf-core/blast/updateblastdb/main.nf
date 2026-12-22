// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BLAST_UPDATEBLASTDB {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7de8a915dc32a445b25cea285613ba057b541f3fc66b68e5b23ed3644983cbf6/data'
        : 'community.wave.seqera.io/library/blast:2.17.0--a51b330429a7bfa2'}"

    input:
    tuple val(meta), val(name)

    output:
    tuple val(meta), path(prefix), emit: db
    tuple val("${task.process}"), val("updateblastdb"), eval("update_blastdb.pl -version 2>&1 | tail -n1 | rev | cut -f1 -d ' ' | rev"), topic: versions, emit: versions_updateblastdb

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}; cd ${prefix}

    update_blastdb.pl \\
        ${name} \\
        ${args}

    cd ..

    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/${name}.ndb

    """
}
