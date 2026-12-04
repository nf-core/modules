// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MCSTAGING_PHENOIMAGER2MC {
    tag "$meta.id"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e9/e96bdc0f4595f7e4c5a29ad1545413c45485c5fb3c3b556f1858bd44a47f509b/data'
        : 'community.wave.seqera.io/library/ome-types_pip_python_phenoimager2mc:eea436977600e1cb'}"

    input:
    tuple val(meta) , path(tiles, stageAs: "tiles/*")

    output:
    tuple val(meta), path("*.tif"), emit: tif
    tuple val("${task.process}"), val('phenoimager2mc'), eval('python /phenoimager2mc/scripts/phenoimager2mc.py --version | sed "s/v//g"'), emit: versions_phenoimager2mc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
WARNING: This module has been deprecated. Please use nf-core/modules/phenoimager2mc

Reason:
Renamed module to match the tool/subtool convention
"""
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    assert false: deprecation_message
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "Phenoimager2mc module in conda does not exist. Please use Docker / Singularity / Podman instead."
    }
    """
    python /phenoimager2mc/scripts/phenoimager2mc.py \
        -i ${tiles} \
        -o "${prefix}.tif" \
        $args

    sed -i -E 's/UUID="urn:uuid:[[:xdigit:]]{8}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{12}"/                                                    /g' ${prefix}.tif
    """
}
