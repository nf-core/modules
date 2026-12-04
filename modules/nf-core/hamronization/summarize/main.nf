// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HAMRONIZATION_SUMMARIZE {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cc/cce93bc534ef10892b47d777f54ad1bd8810fc982018c6747c805b818bf43217/data'
        : 'community.wave.seqera.io/library/hamronization:1.4.1--b9200c45178c5261'}"

    input:
    path reports
    val format

    output:
    path ("hamronization_combined_report.json"), optional: true, emit: json
    path ("hamronization_combined_report.tsv"), optional: true, emit: tsv
    path ("hamronization_combined_report.html"), optional: true, emit: html
    tuple val("${task.process}"), val('hamronization'), eval("hamronize --version 2>&1 | sed 's/hamronize //'"), topic: versions, emit: versions_hamronization

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def outformat = format == 'interactive' ? 'html' : format
    """
    hamronize \\
        summarize \\
        ${reports.join(' ')} \\
        -t ${format} \\
        ${args} \\
        -o hamronization_combined_report.${outformat}
    """

    stub:
    def outformat = format == 'interactive' ? 'html' : format
    """
    touch hamronization_combined_report.${outformat}
    """
}
