// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PBTK_PBINDEX {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e7/e72a0af716c80aed8c2a66ff885ac1db958ede5956be33e4072ca438e70c2dbc/data'
        : 'community.wave.seqera.io/library/pbtk:3.5.0--402622385d6cc3ff'}"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.pbi"), emit: pbi
    tuple val("${task.process}"), val('pbtk'), eval("pbindex --version | head -n1 | cut -d' ' -f2"), emit: versions_pbindex, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    pbindex \\
        -j $task.cpus \\
        $bam
    """

    stub:
    """
    touch ${bam}.pbi
    """
}
