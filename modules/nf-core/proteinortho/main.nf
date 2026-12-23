// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PROTEINORTHO {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4f/4f1696d58e11e2fae372775a58ada10a358b629c1f47b2852c4526743b335846/data'
        : 'community.wave.seqera.io/library/diamond_proteinortho_perl_python:64efc318be4b1776'}"

    input:
    tuple val(meta), path(fasta_files, stageAs: "?/*")

    output:
    tuple val(meta), path("${prefix}.proteinortho.tsv")  , emit: orthologgroups
    tuple val(meta), path("${prefix}.proteinortho-graph"), emit: orthologgraph
    tuple val(meta), path("${prefix}.blast-graph")       , emit: blastgraph
    tuple val("${task.process}"), val('proteinortho'), eval("proteinortho --version 2>&1")                            , topic: versions, emit: versions_proteinortho
    tuple val("${task.process}"), val('diamond')     , eval("diamond version 2>/dev/null | sed '1!d;s/^.*version //'"), topic: versions, emit: versions_diamond

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_sorted = fasta_files.sort { a, b -> a.name <=> b.name }.join(' ')
    """
    export PERL_HASH_SEED=0 # Set seed for reproducibility
    proteinortho \\
        ${args} \\
        -cpus=${task.cpus} \\
        -project=${prefix} \\
        ${fasta_sorted}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.proteinortho.tsv
    touch ${prefix}.proteinortho-graph
    touch ${prefix}.blast-graph
    """
}
