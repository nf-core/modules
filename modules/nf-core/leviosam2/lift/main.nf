// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process LEVIOSAM2_LIFT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/22/2293ed48f3f05985cc841129b66dea67056d38b25747e59e4dac536eaedc0384/data'
        : 'community.wave.seqera.io/library/leviosam2:0.5.0--4dc0765d8f708071'}"

    input:
    tuple val(meta), path(input)
    tuple val(meta2), path(clft)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val("${task.process}"), val('leviosam2'), eval("leviosam2 --version"), emit: versions_leviosam2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    leviosam2 \\
        lift \\
        -t ${task.cpus} \\
        -C ${clft} \\
        -a ${input} \\
        -p ${prefix} \\
        -O bam \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam
    """
}
