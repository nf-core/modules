// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process INSERTSIZE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ac/ac9d9f615a4fc9d4228da008c86b1211d934be3c1b72e8022f7e39c4f9149cec/data'
        : 'community.wave.seqera.io/library/insertsize:1.0.2--7a295a9fb2f600b8'}"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.txt.gz"), emit: sizes
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('insertsize'), val('1.0.2'), topic: versions, emit: versions_insertsize

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail

    insize \\
        ${args} \\
        ${bam} \\
        | gzip -n > ${prefix}.txt.gz
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    echo "" | gzip > ${prefix}.txt.gz
    """
}
