// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_ENDCOUNTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(bam), val(library)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.ends.plus.bedgraph"), path("${prefix}.ends.minus.bedgraph"), emit: ends
    tuple val(meta), path("${prefix}.cap.plus.bedgraph"), path("${prefix}.cap.minus.bedgraph"), emit: cap, optional: true
    tuple val(meta), path("${prefix}.cov.plus.bedgraph"), path("${prefix}.cov.minus.bedgraph"), emit: coverage, optional: true
    tuple val(meta), path("${prefix}.cov.bedgraph"), emit: coverage_unstranded, optional: true
    tuple val(meta), path("${prefix}.end-counts.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def fasta_arg = fasta ? "--fasta ${fasta}" : ''
    prefix        = task.ext.prefix ?: "${meta.id}_${library}"
    """
    degrseq end-counts \\
        --bam ${bam} \\
        ${fasta_arg} \\
        --library ${library} \\
        --prefix "${prefix}" \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix  = task.ext.prefix ?: "${meta.id}_${library}"
    def cap = library == '5P' ? "touch \"${prefix}.cap.plus.bedgraph\" \"${prefix}.cap.minus.bedgraph\"" : ''
    def cov = !args.contains('--write_coverage') ? '' : library == '5P' ? "touch \"${prefix}.cov.plus.bedgraph\" \"${prefix}.cov.minus.bedgraph\"" : "touch \"${prefix}.cov.bedgraph\""
    """
    touch "${prefix}.ends.plus.bedgraph"
    touch "${prefix}.ends.minus.bedgraph"
    touch "${prefix}.end-counts.stats.json"
    ${cap}
    ${cov}
    """
}
