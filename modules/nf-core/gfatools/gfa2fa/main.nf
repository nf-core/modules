// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GFATOOLS_GFA2FA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/11/11204c474a2c580718e346f54105016abcdf7c7cc4bc12cd825aaa7d40382a31/data'
        : 'community.wave.seqera.io/library/gfatools:0.5.5--b46e1680da736c71'}"

    input:
    tuple val(meta), path(gfa)

    output:
    tuple val(meta), path("*.fasta.gz"), emit: fasta
    tuple val("${task.process}"), val('gfatools'), eval("gfatools version | sed '1!d; s/.* //'"), topic: versions, emit: versions_gfatools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    gfatools \\
        gfa2fa \\
        $args \\
        $gfa \\
        | gzip -c > ${prefix}.fasta.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fasta.gz
    """
}
