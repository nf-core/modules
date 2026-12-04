// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FGBIO_GROUPREADSBYUMI {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4d/4d1150a2e123f49f8c268f0ab429847afae642376fa52af713b846b084df4a9f/data'
        : 'community.wave.seqera.io/library/fgbio:3.1.2--6e9400d507a9dc55'}"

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
    // fgbio global options must precede the tool name
    def compression = args.find(/(?<=--compression[= ])\d+/) ?: '1'
    def async_io = args.find(/(?<=--async-io[= ])(true|false)/) ?: 'false'
    args = args.replaceAll(/--compression[= ]\d+/, '').replaceAll(/--async-io[= ](true|false)/, '')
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
        --compression=${compression} \\
        --async-io=${async_io} \\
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
