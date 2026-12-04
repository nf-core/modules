// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process WGET {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b0/b025675097739282b2638a9d56b70bee6a579b72c2b97de6bbe2b28524e5496d/data'
        : 'community.wave.seqera.io/library/wget:1.25.0--e851624b43a1d516'}"

    input:
    tuple val(meta), val(url), val(suffix)

    output:
    tuple val(meta), path("${prefix}.${suffix}"), emit: outfile
    tuple val("${task.process}"), val('wget'), eval('wget --version | head -1 | cut -d " " -f 3'), emit: versions_wget, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    wget \\
        -O - \\
        ${args} \\
        ${url} \\
        > ${prefix}.${suffix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.${suffix}
    """
}
