// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEQUENZAUTILS_BAM2SEQZ {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/85/8598da15d13cd2b4862fc5946a5977bff0c2e89903c433f6c1940e57d2a43f0b/data'
        : 'community.wave.seqera.io/library/samtools_sequenza-utils_python:aa078bfc49b19781'}"

    input:
    tuple val(meta), path(normalbam), path(tumourbam)
    path fasta
    path wigfile

    output:
    tuple val(meta), path("*.gz"), emit: seqz
    tuple val("${task.process}"), val("sequenzautils"), eval("sequenza-utils 2>&1 | sed '/version/!d;s/.*version //;s/ .*//'"), topic: versions, emit: versions_sequenzautils

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    sequenza-utils \\
        bam2seqz \\
        ${args} \\
        -n ${normalbam} \\
        -t ${tumourbam} \\
        --fasta ${fasta} \\
        -gc ${wigfile} \\
        -o ${prefix}.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.gz
    """
}
