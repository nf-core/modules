// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process VEPRS_CACHEBUILDER {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/46/464978a9a3b795879d81a1c87bf6ccc53d313181e0205dfb421ac0e1d81296b7/data'
        : 'community.wave.seqera.io/library/vep-rs:1.1.0--ae53f0541bb7adc1'}"

    input:
    tuple val(meta), path(gff3)
    tuple val(meta2), path(fasta), path(fai), path(gzi)
    tuple val(meta3), path(protein_fasta)
    val genome
    val species
    val cache_version

    output:
    tuple val(meta), path("${prefix}"), emit: cache
    tuple val("${task.process}"), val('vep-rs'), eval("vep --version | sed '1!d;s/^vep //'"), topic: versions, emit: versions_veprs

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def genome_fasta = fasta ? "--genome-fasta ${fasta}" : ''
    def proteins = protein_fasta ? "--fasta ${protein_fasta}" : ''
    """
    vep-cache-builder \\
        --release ${cache_version} \\
        --assembly ${genome} \\
        --species ${species} \\
        --gff3 ${gff3} \\
        ${genome_fasta} \\
        ${proteins} \\
        ${args} \\
        --output-dir ${prefix}/${species}/${cache_version}_${genome}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}/${species}/${cache_version}_${genome}/transcripts
    touch ${prefix}/${species}/${cache_version}_${genome}/info.json
    """
}
