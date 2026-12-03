// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEQCLUSTER_COLLAPSE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e9/e9a10d43666a94881b8528487713abfe900c777518f00b2e9d9a7376d936aec3/data'
        : 'community.wave.seqera.io/library/seqcluster_python_setuptools:e2df349de0562804'}"

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("*.fastq.gz") , emit: fastq
    tuple val("${task.process}"), val('seqcluster'), eval("seqcluster --version 2>&1 | tail -n 1 | sed 's/^seqcluster //'"), topic: versions, emit: versions_seqcluster

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("$fastq" == "${prefix}.fastq.gz") error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    """
    seqcluster \\
        collapse \\
        $args \\
        -f $fastq  \\
        -o collapsed

    gzip collapsed/*_trimmed.fastq
    mv collapsed/*_trimmed.fastq.gz ${prefix}.fastq.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
