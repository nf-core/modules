// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BASICPY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7d671f751f072cfb55f68a5a7804e4d120ee7e86dad2c85ec954190dec791b77/data'
        : 'community.wave.seqera.io/library/pip_basicpy_gradient-free-optimizers_hyperactive_imagecodecs:77cc70897ac4c18e'}"

    input:
    tuple val(meta), path(image)

    output:
    tuple val(meta), path("*-dfp.ome.tif"), path("*-ffp.ome.tif"), emit: profiles
    // WARN: eval() outputs are only allowed with Bash scripts, not with the python template. Please update this string when bumping basicpy in environment.yml.
    tuple val("${task.process}"), val('basicpy'), val("1.2.0"), emit: versions_basicpy, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'basicpy.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}-dfp.ome.tif
    touch ${prefix}-ffp.ome.tif
    """
}
