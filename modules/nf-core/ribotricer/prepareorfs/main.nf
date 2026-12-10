// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RIBOTRICER_PREPAREORFS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4d/4db4b15e38e623e3052b132710263c71c830f646dcc37d4c827aff4f47feb439/data'
        : 'community.wave.seqera.io/library/ribotricer_python_scipy:a41880d9bb652035'}"

    input:
    tuple val(meta), path(fasta), path(gtf)

    output:
    tuple val(meta), path("*_candidate_orfs.tsv"), emit: candidate_orfs
    tuple val("${task.process}"), val('ribotricer'), eval("ribotricer --version 2>&1 | sed -n 's/^ribotricer, version //p'"), topic: versions, emit: versions_ribotricer

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    ribotricer prepare-orfs \\
        --gtf ${gtf} \\
        --fasta ${fasta} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_candidate_orfs.tsv
    """
}
