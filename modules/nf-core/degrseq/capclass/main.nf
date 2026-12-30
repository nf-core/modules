// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_CAPCLASS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/41/41650d0980a9f1b848333539ea3135c4c7591da02340436d304207c9a909be4e/data'
        : 'community.wave.seqera.io/library/degrseq:0.2.0--cb5089693c8f52e6'}"

    input:
    tuple val(meta), path(ends_plus, stageAs: 'ends_plus_?/*'), path(ends_minus, stageAs: 'ends_minus_?/*'), path(ug_plus, stageAs: 'ug_plus_?/*'), path(ug_minus, stageAs: 'ug_minus_?/*'), path(regions)
    tuple val(meta2), path(lengths)

    output:
    tuple val(meta), path("${prefix}.plus.bedgraph"), path("${prefix}.minus.bedgraph"), emit: sums
    tuple val(meta), path("${prefix}.uG.plus.bedgraph.gz"), path("${prefix}.uG.minus.bedgraph.gz"), emit: ug_sums
    tuple val(meta), path("${prefix}.peaks.bed"), emit: peaks
    tuple val(meta), path("${prefix}.capped.bed"), emit: capped
    tuple val(meta), path("${prefix}.noncapped.bed"), emit: noncapped
    tuple val(meta), path("${prefix}.cap-class.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    degrseq cap-class \\
        --ends_plus ${ends_plus} \\
        --ends_minus ${ends_minus} \\
        --ug_plus ${ug_plus} \\
        --ug_minus ${ug_minus} \\
        --features ${regions} \\
        --lengths ${lengths} \\
        --prefix "${prefix}" \\
        --compress \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.plus.bedgraph" "${prefix}.minus.bedgraph"
    echo "" | gzip -n > "${prefix}.uG.plus.bedgraph.gz"
    echo "" | gzip -n > "${prefix}.uG.minus.bedgraph.gz"
    touch "${prefix}.peaks.bed"
    touch "${prefix}.capped.bed" "${prefix}.noncapped.bed"
    touch "${prefix}.cap-class.stats.json"
    """
}
