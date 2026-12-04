// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GATK_INDELREALIGNER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a6/a696e0bca6d5d704d2c4d8499c43279854adc1607f616ef0409968c8d11d5bfe/data'
        : 'community.wave.seqera.io/library/gatk:3.8--87c5a0aa3c028cf2'}"

    input:
    tuple val(meta), path(bam), path(bai), path(intervals)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)
    tuple val(meta4), path(dict)
    tuple val(meta5), path(known_vcf)

    output:
    tuple val(meta), path("*.bam"), path("*.bai"), emit: bam
    tuple val("${task.process}"), val('gatk'), eval('gatk3 --version'), emit: versions_gatk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def known = known_vcf ? "-known ${known_vcf}" : ""

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, set prefix in module configuration to disambiguate!")
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK IndelRealigner] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    """
    gatk3 \\
        -Xmx${avail_mem}M \\
        -T IndelRealigner \\
        -R ${fasta} \\
        -I ${bam} \\
        --targetIntervals ${intervals} \\
        ${known} \\
        -o ${prefix}.bam \\
        ${args}

    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, set prefix in module configuration to disambiguate!")
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK IndelRealigner] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai

    """
}
