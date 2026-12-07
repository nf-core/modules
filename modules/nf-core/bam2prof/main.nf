// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BAM2PROF {
    tag "$meta.id"
    label 'process_single'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/60/60fc820d6919b2373ace879643150128483e5600d3ca03f2cf768a15811d5641/data'
        : 'community.wave.seqera.io/library/bam2prof:1.1.1--1646affa81d00ad2'}"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}_5p.prof"), emit: prof_5p
    tuple val(meta), path("${prefix}_3p.prof"), emit: prof_3p
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('bam2prof'), val('1.1.1'), emit: versions_bam2prof, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    prefix        = task.ext.prefix ?: "${meta.id}"
    // With -fa, the substitution profiles are restricted to non-CpG sites (or CpG sites with -cpg)
    def reference = fasta ? "-fa ${fasta}" : ''
    """
    bam2prof \\
        ${args} \\
        ${reference} \\
        -5p ${prefix}_5p.prof \\
        -3p ${prefix}_3p.prof \\
        ${bam}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_5p.prof
    touch ${prefix}_3p.prof
    """
}
