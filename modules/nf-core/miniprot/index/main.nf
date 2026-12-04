// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MINIPROT_INDEX {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2e/2e3317928411909feb40290563d24eef513d8220554b7e0379cb6760b3ce23c0/data'
        : 'community.wave.seqera.io/library/miniprot:0.18--c44278b17bf73eba'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.mpi"), emit: index
    tuple val("${task.process}"), val('miniprot'), eval("miniprot --version"), topic: versions, emit: versions_miniprot

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    miniprot \\
        -t $task.cpus \\
        -d ${fasta.baseName}.mpi \\
        $args \\
        $fasta
    """

    stub:
    """
    touch ${fasta.baseName}.mpi
    """
}
