// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MCSTAGING_IMC2MC {
    tag "$meta.id"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8d/8d01ec0f937bfe17ed23ab69d7d877cd3446c2b014326d32cbed0511d316343c/data'
        : 'community.wave.seqera.io/library/ome-types_pip_python_readimc_pruned:ea10c899f4315c69'}"

    input:
    tuple val(meta) , path(txtfile)

    output:
    tuple val(meta), path("*.tif"), emit: tif
    tuple val("${task.process}"), val('imc2mc'), eval("python /imc2mc/scripts/imc2mc.py --version | sed 's/v//g'"), emit: versions_imc2mc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
WARNING: This module has been deprecated. Please use nf-core/modules/imc2mc

Reason:
Renamed module to match the tool/subtool convention
"""
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    assert false: deprecation_message
    """
    python /imc2mc/scripts/imc2mc.py \
        -i ${txtfile} \
        -o "${prefix}.tif" \
        $args

    """
}
