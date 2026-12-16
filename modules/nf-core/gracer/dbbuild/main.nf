// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GRACER_DBBUILD {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c4/c4d161c1cce2baeababa598b51aa11c87c1c38d628a65499c87f6b9e05c3bcfe/data'
        : 'community.wave.seqera.io/library/blast_gracer_igblast:836ad4e0fd09a017'}"

    input:
    tuple val(meta), path(build_config)

    output:
    tuple val(meta), path("${prefix}"), emit: db
    tuple val(meta), path("${prefix}.lock.yml"), emit: lockfile
    tuple val("${task.process}"), val('gracer'), eval('gracer --version'), topic: versions, emit: versions_gracer

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def config = build_config ? "--build-config ${build_config}" : ''
    """
    # gracer reads these at start-up: where to build the database, where to
    # keep downloads, and where numba may cache compiled code (the package
    # directory is read-only in a container).
    export GRACER_DB_DIR="\$PWD/${prefix}"
    export GRACER_CACHE_DIR="\$PWD/gracer_cache"
    export NUMBA_CACHE_DIR="\$PWD/numba_cache"

    gracer db build \\
        ${config} \\
        ${args}

    # Copied, not moved: gracer annotate reads the lockfile inside the
    # database for its run record.
    cp ${prefix}/gracer-build.lock.yml ${prefix}.lock.yml
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    mkdir -p ${prefix}/hmms ${prefix}/germlines
    touch ${prefix}/database.json
    touch ${prefix}/build_info.yml
    touch ${prefix}/gracer-build.lock.yml
    touch ${prefix}.lock.yml
    """
}
