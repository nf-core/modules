// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_SCALEFACTOR {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(ends_plus), path(ends_minus), path(body_plus), path(body_minus)
    tuple val(meta2), path(regions)

    output:
    tuple val(meta), path("${prefix}.scale_factor.txt"), emit: factor
    tuple val(meta), path("${prefix}.scale-factor.genes.tsv"), emit: genes, optional: true
    tuple val(meta), path("${prefix}.scale-factor.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    degrseq scale-factor \\
        --ends_plus ${ends_plus} \\
        --ends_minus ${ends_minus} \\
        --body_plus ${body_plus} \\
        --body_minus ${body_minus} \\
        --regions ${regions} \\
        --prefix "${prefix}" \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def genes = args.contains('--write_genes') ? "touch \"${prefix}.scale-factor.genes.tsv\"" : ''
    """
    touch "${prefix}.scale_factor.txt"
    touch "${prefix}.scale-factor.stats.json"
    ${genes}
    """
}
