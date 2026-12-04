// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ANTISMASH_ANTISMASHDOWNLOADDATABASES {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/df/df9f4e3d310ed1ae1e2b93fcda1868544b0e922873c9b8929037f25a11507944/data'
        : 'community.wave.seqera.io/library/antismash:8.0.4--1859f3162efda5e2'}"

    output:
    path "antismash_db", emit: database
    tuple val("${task.process}"), val('antismash'), eval("antismash --version | sed 's/antiSMASH //;s/-.*//g'"), emit: versions_antismash, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    download-antismash-databases \\
        --database-dir antismash_db \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "download-antismash-databases --database-dir antismash_db ${args}"

    mkdir antismash_db
    mkdir antismash_db/as-js
    mkdir antismash_db/clusterblast
    mkdir antismash_db/clustercompare
    mkdir antismash_db/comparippson
    mkdir antismash_db/knownclusterblast
    mkdir antismash_db/mite
    mkdir antismash_db/nrps_pks
    mkdir antismash_db/pfam
    mkdir antismash_db/resfam
    mkdir antismash_db/tigrfam
    """
}
