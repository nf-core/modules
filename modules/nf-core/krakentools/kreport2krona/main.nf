// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KRAKENTOOLS_KREPORT2KRONA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/49501c4694be64bbad1e2e71ce2efc4e4d0340869c96551aea61ecf590ee7027/data'
        : 'community.wave.seqera.io/library/krakentools:1.2.1--4ad447641ec1da1d'}"

    input:
    tuple val(meta), path(kreport)

    output:
    tuple val(meta), path("${prefix}.txt"), emit: txt
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('krakentools'), val('1.2.1'), topic: versions, emit: versions_krakentools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    if ( kreport.name == "${prefix}.txt" ) {
        error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    }
    """
    kreport2krona.py \\
        -r "${kreport}" \\
        -o "${prefix}.txt" \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.txt"
    """
}
