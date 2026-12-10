// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process COREOGRAPH {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0e/0e1e0fee467e5deb8cde355e3caa3929ff66f26990415410c203bcb7b205da84/data'
        : 'community.wave.seqera.io/library/unetcoreograph:2.4.6--4464d96590196aa9'}"

    input:
    tuple val(meta), path(image)

    output:
    tuple val(meta), path("*[0-9]*.tif")     , emit: cores
    tuple val(meta), path("masks/*.tif")     , emit: masks
    tuple val(meta), path("TMA_MAP.tif")     , emit: tma_map
    tuple val(meta), path("Coremask.tif")    , emit: coremask
    tuple val(meta), path("centroidsY-X.txt"), emit: centroids
    tuple val("${task.process}"), val('coreograph'), val("2.4.6"), topic: versions, emit: versions_coreograph
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping unetcoreograph in environment.yml.

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''

    """
    export MPLCONFIGDIR=\$PWD

    unetcoreograph \\
        --imagePath ${image} \\
        --outputPath . \\
        $args
    """

    stub:
    """
    touch 1.ome.tif
    mkdir -p masks
    touch masks/1_mask.tif
    touch TMA_MAP.tif
    touch Coremask.tif
    touch centroidsY-X.txt
    """
}
