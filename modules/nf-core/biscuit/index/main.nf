// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BISCUIT_INDEX {
    tag "$fasta"
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5f/5f7c802567123b38e1048711b0a819fd88d54b6dfab612de9b64503f3b931023/data'
        : 'community.wave.seqera.io/library/biscuit:1.11.0.20261112--34c9bb9578d82039'}"

    input:
    tuple val(meta), path(fasta, name:"BiscuitIndex/")

    output:
    tuple val(meta), path("BiscuitIndex"), emit: index
    tuple val("${task.process}"), val('biscuit'), eval("biscuit version |& sed '1!d; s/^.*BISCUIT Version: //'"), emit: versions_biscuit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    biscuit \\
        index \\
        $args \\
        $fasta
    """

    stub:
    """
    touch ${fasta}.bis.amb
    touch ${fasta}.bis.ann
    touch ${fasta}.bis.pac
    touch ${fasta}.dau.bwt
    touch ${fasta}.dau.sa
    touch ${fasta}.par.bwt
    touch ${fasta}.par.sa
    """
}
