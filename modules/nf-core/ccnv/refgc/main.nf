// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CCNV_REFGC {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d1/d11c077695829b63d3e0f0b6be02599accc4d07c8f27b5b803f81f8fd8d5bd15/data'
        : 'community.wave.seqera.io/library/ccnv:2.0.0--9e93dc0efcf374cb'}"

    input:
    tuple val(meta), path(fasta), path(fai)

    output:
    tuple val(meta), path("*.gc.ccnv"), emit: gc_ccnv
    tuple val(meta), path("*.ref_gc_qc.json"), emit: qc_json
    tuple val("${task.process}"), val('ccnv'), eval("ccnv --version 2>&1 | sed 's/ccnv //'"), topic: versions, emit: versions_ccnv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    ccnv ref-gc \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${args} \\
        ${fasta}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}.gc.ccnv
    touch ${prefix}.ccnv.ref_gc_qc.json
    """
}
