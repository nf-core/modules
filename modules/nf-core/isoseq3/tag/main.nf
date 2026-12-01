// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ISOSEQ3_TAG {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2b/2b21311d5c59c38a55b4ee815fa6ed6036f0b7bc420c799801d5ccc7d4a3dc0d/data'
        : 'community.wave.seqera.io/library/isoseq3:4.0.0--0fe48712b5884bfe'}"

    input:
    tuple val(meta), path(bam)
    val design

    output:
    tuple val(meta), path("*.flt.bam")                  , emit: bam
    tuple val(meta), path("*.flt.bam.pbi")              , emit: pbi
    tuple val("${task.process}"), val('isoseq3'), eval("isoseq tag --version | sed -n '1s/isoseq tag \\([0-9.]*\\).*/\\1/p'"), topic: versions, emit: versions_isoseq3

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
    WARNING: This module has been deprecated. Please use nf-core/modules/isoseq/tag

    Reason:
    The isoseq3 conda package is frozen at 4.0.0 and now only wraps the actively
    maintained isoseq package. isoseq/tag provides the same functionality under
    the current isoseq release.
    """
    assert false: deprecation_message
}
