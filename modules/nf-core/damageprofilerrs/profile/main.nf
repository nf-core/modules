// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DAMAGEPROFILERRS_PROFILE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/76/76ffc037c1ad481d3fc6711de206e88b68e785445d8f862b0e531aaa998a4710/data'
        : 'community.wave.seqera.io/library/damageprofiler-rs:1.0.0--92e8e4a7af14b3e5'}"

    input:
    tuple val(meta), path(input), path(index)
    tuple val(meta2), path(fasta), path(fai)
    path regions
    path mask_bed
    path references_file

    output:
    tuple val(meta), path("${prefix}/damageprofiler-rs.json"), emit: json
    tuple val(meta), path("${prefix}/report.html"), emit: html, optional: true
    tuple val(meta), path("${prefix}/*.tsv"), emit: tsv
    tuple val(meta), path("${prefix}/plots/*.svg"), emit: svg, optional: true
    tuple val(meta), path("${prefix}/compat"), emit: compat, optional: true
    tuple val("${task.process}"), val('damageprofiler-rs'), eval("damageprofiler-rs --version | sed 's/^damageprofiler-rs //'"), topic: versions, emit: versions_damageprofilerrs

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "--reference ${fasta}" : ''
    def regions_arg = regions ? "--regions ${regions}" : ''
    def mask_arg = mask_bed ? "--mask-bed ${mask_bed}" : ''
    def references_arg = references_file ? "--references-file ${references_file}" : ''
    """
    damageprofiler-rs profile \\
        --input ${input} \\
        --outdir ${prefix} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${regions_arg} \\
        ${mask_arg} \\
        ${references_arg} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    mkdir -p ${prefix}/plots
    touch ${prefix}/damageprofiler-rs.json
    touch ${prefix}/report.html
    touch ${prefix}/composition.tsv
    touch ${prefix}/counts.tsv
    touch ${prefix}/edit_distance.tsv
    touch ${prefix}/frequencies.tsv
    touch ${prefix}/identity.tsv
    touch ${prefix}/lengths.tsv
    touch ${prefix}/strata.tsv
    touch ${prefix}/plots/damage.svg
    touch ${prefix}/plots/edit_distance.svg
    touch ${prefix}/plots/identity.svg
    touch ${prefix}/plots/lengths.svg
    """
}
