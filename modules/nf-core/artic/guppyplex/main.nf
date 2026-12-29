// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ARTIC_GUPPYPLEX {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/34/34bba1e0e34311a4c2831ca743e594be3baf0d474b3d211beaa4ed1dc97e6ad4/data'
        : 'community.wave.seqera.io/library/artic:1.12.1--d7610cb5861f0c4e'}"

    input:
    tuple val(meta), path(fastq_dir)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: fastq
    tuple val("${task.process}"), val('artic'), eval('artic -v 2>&1 | grep "^artic " | sed "s/^artic //; s/ .*$//" | head -1')   , emit: versions_artic, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    artic \\
        guppyplex \\
        ${args} \\
        --directory ${fastq_dir} \\
        --output ${prefix}.fastq

    pigz -p ${task.cpus} *.fastq
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    gzip() { pigz; }
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
