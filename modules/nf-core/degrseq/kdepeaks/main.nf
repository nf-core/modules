// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_KDEPEAKS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/41/41650d0980a9f1b848333539ea3135c4c7591da02340436d304207c9a909be4e/data'
        : 'community.wave.seqera.io/library/degrseq:0.2.0--cb5089693c8f52e6'}"

    input:
    tuple val(meta), path(ends_plus), path(ends_minus), path(body_plus), path(body_minus), path(scale_factor)
    tuple val(meta2), path(lengths)

    output:
    tuple val(meta), path("${prefix}.end_features.bed"), emit: features
    tuple val(meta), path("${prefix}.density_plus.bedgraph.gz"), path("${prefix}.density_minus.bedgraph.gz"), emit: density, optional: true
    tuple val(meta), path("${prefix}.kde-peaks.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    degrseq kde-peaks \\
        --ends_plus ${ends_plus} \\
        --ends_minus ${ends_minus} \\
        --body_plus ${body_plus} \\
        --body_minus ${body_minus} \\
        --scale_factor ${scale_factor} \\
        --lengths ${lengths} \\
        --prefix "${prefix}" \\
        --compress \\
        ${args}
    """

    stub:
    def args    = task.ext.args ?: ''
    prefix      = task.ext.prefix ?: "${meta.id}"
    def density = args.contains('--write_density') ? "echo '' | gzip -n > \"${prefix}.density_plus.bedgraph.gz\"; echo '' | gzip -n > \"${prefix}.density_minus.bedgraph.gz\"" : ''
    """
    touch "${prefix}.end_features.bed"
    touch "${prefix}.kde-peaks.stats.json"
    ${density}
    """
}
