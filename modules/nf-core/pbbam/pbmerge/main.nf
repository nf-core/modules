// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PBBAM_PBMERGE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9d/9d57632177587090a768ee9759ae2ccfe1d7ccd15c8f7be1fa3ecbb90af16593/data'
        : 'community.wave.seqera.io/library/pbbam:2.4.0--7690de524a990ac6'}"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val(meta), path("*.pbi"), emit: pbi
    tuple val("${task.process}"), val('pbbam'), eval("pbmerge --version | head -n1 | sed 's/pbmerge //' | sed -E 's/ .+//'"), emit: versions_pbbam, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
WARNING: This module has been deprecated. Please use nf-core/modules/pbtk/pbmerge

Reason:
This module is no longer fit for purpose because pbbam has been deprecated by PacificBiosciences

"""
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    assert false: deprecation_message
    """
    pbmerge \\
        -o ${prefix}.bam \\
        $args \\
        *.bam

    """
}
