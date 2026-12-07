// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ORFIPY {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/53/530ba1f90322fd1cc66ccfc645fc6c9c16472f27df9a628d51de44afc8f746f7/data'
        : 'community.wave.seqera.io/library/orfipy:0.0.4--73ac4545a7fd1855'}"

    input:
    tuple val(meta), path(infile)

    output:
    tuple val(meta), path("${prefix}/${prefix}.bed"), emit: bed
    tuple val("${task.process}"), val('orfipy'), eval("orfipy --version | sed 's/.*version //'"), emit: versions_orfipy, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    orfipy \\
        ${infile} \\
        --outdir ${prefix} \\
        --bed ${prefix}.bed \\
        --procs ${task.cpus} \\
        $args
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    mkdir -p ${prefix}/
    touch ${prefix}/${prefix}.bed
    """
}
