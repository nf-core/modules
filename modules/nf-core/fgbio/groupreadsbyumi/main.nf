// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FGBIO_GROUPREADSBYUMI {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8a/8a187c4584f2b7560308084cb211a265064eefea0493b90daef3f0d30f97b2a0/data'
        : 'community.wave.seqera.io/library/fgbio:4.1.1--e4bc40d8dc967d7d'}"

    input:
    tuple val(meta), path(bam)
    val strategy

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val(meta), path("*histogram.txt"), emit: histogram
    tuple val(meta), path("*read-metrics.txt"), emit: read_metrics
    tuple val("${task.process}"), val('fgbio'), eval('fgbio --version 2>&1 | tr -d "[:cntrl:]" | sed -e "s/^.*Version: //;s/\\[.*$//"'), topic: versions, emit: versions_fgbio

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}_umi-grouped"
    def mem_gb = task.memory ? Math.max(1, task.memory.giga - 1) : 8
    if (!task.memory) {
        log.info('[fgbio GroupReadsByUmi] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }

    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        GroupReadsByUmi \\
        -s ${strategy} \\
        ${args} \\
        -i ${bam} \\
        -o ${prefix}.bam \\
        -f ${prefix}_histogram.txt \\
        --grouping-metrics ${prefix}_read-metrics.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}_umi-grouped"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}_histogram.txt
    touch ${prefix}_read-metrics.txt
    """
}
