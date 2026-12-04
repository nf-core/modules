// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CHECKV_UPDATEDATABASE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/db/db42ac5036533feb8a4fc70ee914c9b46679401f61c607a52fe71627d10fc29e/data'
        : 'community.wave.seqera.io/library/checkv_diamond:4a96e11122b987fa'}"

    input:
    tuple val(meta), path (fasta)
    path db

    output:
    tuple val(meta), path("${prefix}/*"), emit: checkv_db
    tuple val("${task.process}"), val("checkv"), eval("checkv -h 2>&1 | sed '1!d;s/^.*CheckV v//;s/:.*//'"), topic: versions, emit: versions_checkv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix    = task.ext.prefix ?: "${meta.id}"
    def checkv_db = db ?: ''
    def update_sequence = fasta ?: ''
    """
    checkv update_database \\
        --threads $task.cpus \\
        $args \\
        $checkv_db \\
        ./$prefix/  \\
        $update_sequence
    """

    stub:
    prefix    = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}/
    touch ${prefix}/README.txt
    """

}
