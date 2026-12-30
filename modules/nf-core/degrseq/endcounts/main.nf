// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_ENDCOUNTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/41/41650d0980a9f1b848333539ea3135c4c7591da02340436d304207c9a909be4e/data'
        : 'community.wave.seqera.io/library/degrseq:0.2.0--cb5089693c8f52e6'}"

    input:
    tuple val(meta), path(bam), val(library)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.ends.plus.bedgraph"), path("${prefix}.ends.minus.bedgraph"), emit: ends
    tuple val(meta), path("${prefix}.cap.plus.bedgraph"), path("${prefix}.cap.minus.bedgraph"), emit: cap, optional: true
    tuple val(meta), path("${prefix}.cov.plus.bedgraph.gz"), path("${prefix}.cov.minus.bedgraph.gz"), emit: coverage, optional: true
    tuple val(meta), path("${prefix}.cov.bedgraph.gz"), emit: coverage_unstranded, optional: true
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
        --compress \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix  = task.ext.prefix ?: "${meta.id}_${library}"
    def cap = library == '5P' ? "touch \"${prefix}.cap.plus.bedgraph\" \"${prefix}.cap.minus.bedgraph\"" : ''
    def cov = !args.contains('--write_coverage') ? '' : library == '5P' ? "echo '' | gzip -n > \"${prefix}.cov.plus.bedgraph.gz\"; echo '' | gzip -n > \"${prefix}.cov.minus.bedgraph.gz\"" : "echo '' | gzip -n > \"${prefix}.cov.bedgraph.gz\""
    """
    touch "${prefix}.ends.plus.bedgraph"
    touch "${prefix}.ends.minus.bedgraph"
    touch "${prefix}.end-counts.stats.json"
    ${cap}
    ${cov}
    """
}
