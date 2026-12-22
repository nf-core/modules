// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PNEUMOCAT {
    tag "$meta.id"
    label 'process_low'

    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28e1843b1146da14c6fee2b6a2db5f000a5e1231f98436059afa745f3454816a/data'
        : 'community.wave.seqera.io/library/pneumocat:1.2.1--b7d8d47b02039134'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.xml"), emit: xml
    tuple val(meta), path("*.txt"), emit: txt
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('pneumocat'), val("1.2.1"), topic: versions, emit: versions_pneumocat

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    PneumoCaT.py \\
        --input_directory ./ \\
        ${args} \\
        --threads ${task.cpus} \\
        --output_dir .
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.results.xml
    touch ${prefix}.txt
    """
}
