// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process WIPERTOOLS_REPORTGATHER {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/05/0571e8c5fa79f4afc0cdcd82f5c0c8c5d7c5df8c336e6908e570d35b1562526c/data'
        : 'community.wave.seqera.io/library/wipertools:1.1.5--362069c9f965820e'}"

    input:
    tuple val(meta), path(report)

    output:
    tuple val(meta), path("${prefix}.report"), emit: gathered_report
    tuple val("${task.process}"), val('wipertools'), eval("wipertools reportgather --version"), topic: versions, emit: versions_wipertools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_gather"

    // Check if the output file name is in the list of input files
    if (report.any { file -> file.name == "${prefix}.report" }) {
        error 'Output file name "${prefix}.report" matches one of the input files. Use \"task.ext.prefix\" to disambiguate!.'
    }

    """
    wipertools \\
        reportgather \\
        -r ${report} \\
        -f ${prefix}.report \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_gather"

    // Check if the output file name is in the list of input files
    if (report.any { file -> file.name == "${prefix}.report" }) {
        error 'Output file name "${prefix}.report" matches one of the input files. Use \"task.ext.prefix\" to disambiguate!.'
    }

    """
    touch ${prefix}.report
    """
}
