// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SCIMAP_SPATIALLDA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4e/4e378b3a269664958fa7a36eba031e3466580861c28db8abf69366696bad2230/data'
        : 'community.wave.seqera.io/library/pip_scimap:f0caa606091373b3'}"

    input:
    tuple val(meta), path(phenotyped)

    output:
    tuple val(meta), path("*.csv") , emit: spatial_lda_output
    tuple val(meta), path("*.png") , emit: composition_plot
    tuple val(meta), path("*.html"), emit: motif_location_plot
    // WARN: eval() outputs are only allowed with Bash scripts, not with the python template. Please update this string when bumping scimap in environment.yml.
    tuple val("${task.process}"), val('scimap'), val("2.4.1"), emit: versions_scimap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'spatiallda.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.csv"
    touch "${prefix}.png"
    touch "${prefix}.html"
    """
}
