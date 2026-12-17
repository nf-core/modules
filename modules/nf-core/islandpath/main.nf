// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ISLANDPATH {
    tag "$meta.id"
    label 'process_medium'

    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d2/d2bdac12a50018b92c424910939588afcd5d852db310b5e25171ef36cd5b8d10/data'
        : 'community.wave.seqera.io/library/islandpath_perl-bio-procedural:c32becedc0fee4c8'}"

    input:
    tuple val(meta), path(genome)

    output:
    tuple val(meta), path("*.gff")        , emit: gff
    path "Dimob.log"                      , emit: log
    tuple val("${task.process}"), val('islandpath'), val('1.0.6'), topic: versions, emit: versions_islandpath

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    islandpath \\
        $genome \\
        ${prefix}.gff \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gff
    touch Dimob.log
    """
}
