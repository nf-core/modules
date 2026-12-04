// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PHENOIMAGER2MC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e9/e96bdc0f4595f7e4c5a29ad1545413c45485c5fb3c3b556f1858bd44a47f509b/data'
        : 'community.wave.seqera.io/library/ome-types_pip_python_phenoimager2mc:eea436977600e1cb'}"

    input:
    tuple val(meta), path(tiles, stageAs: "tiles/*")

    output:
    tuple val(meta), path("*.tif"), emit: tif
    tuple val("${task.process}"), val('phenoimager2mc'), eval("phenoimager2mc --version"), topic: versions, emit: versions_phenoimager2mc
    tuple val("${task.process}"), val('python'), eval('python --version | sed -e "s/Python //g"'), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('ome_types'), eval('python -m pip show ome_types | sed -n "s/Version: //p"'), topic: versions, emit: versions_ome_types

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    phenoimager2mc \
        -i ${tiles} \
        -o "${prefix}.tif" \
        ${args}

    sed -i -E \
        -e 's/UUID="urn:uuid:[[:xdigit:]]{8}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{12}"/                                                    /g' \
        ${prefix}.tif
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}.tif
    """
}
