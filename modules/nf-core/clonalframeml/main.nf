// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CLONALFRAMEML {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/72/7205ccaf450d843b79f3207691513ee3e2e6f8e1ad8b3c7b7c01251d57a642a2/data'
        : 'community.wave.seqera.io/library/clonalframeml:1.20--2cda21d90511aba6'}"

    input:
    tuple val(meta), path(newick), path(msa)

    output:
    tuple val(meta), path("*.emsim.txt")                   , emit: emsim, optional: true
    tuple val(meta), path("*.em.txt")                      , emit: em
    tuple val(meta), path("*.importation_status.txt")      , emit: status
    tuple val(meta), path("*.labelled_tree.newick")        , emit: newick
    tuple val(meta), path("*.ML_sequence.fasta")           , emit: fasta
    tuple val(meta), path("*.position_cross_reference.txt"), emit: pos_ref
    tuple val("${task.process}"), val("clonalframeml"), eval("ClonalFrameML -version 2>&1 | sed 's/^.*ClonalFrameML v//'"), topic: versions, emit: versions_clonalframeml

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    ClonalFrameML \\
        $newick \\
        <(gzip -cdf $msa) \\
        $prefix \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.emsim.txt
    touch ${prefix}.em.txt
    touch ${prefix}.importation_status.txt
    touch ${prefix}.labelled_tree.newick
    touch ${prefix}.ML_sequence.fasta
    touch ${prefix}.position_cross_reference.txt
    """
}
