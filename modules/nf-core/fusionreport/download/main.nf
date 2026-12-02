// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FUSIONREPORT_DOWNLOAD {
    tag 'fusionreport'
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ab/abc1bf8e0a8f08f3ceae281aa87f3b25de40b28a1d810804fc223578654e2a64/data'
        : 'community.wave.seqera.io/library/fusion-report_beautifulsoup4_click_colorlog_pruned:a9fa840b783289a2'}"

    input:
    val(meta)

    output:
    tuple val(meta), path("${prefix}"), emit: fusionreport_ref
    tuple val("${task.process}"), val('fusion_report'), eval("fusion_report --version |& sed 's/fusion-report //'"), topic: versions, emit: versions_fusionreport

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    fusion_report download ${args} ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/cosmic.db
    touch ${prefix}/fusiongdb2.db
    touch ${prefix}/mitelman.db
    touch ${prefix}/DB-timestamp.txt
    touch ${prefix}/fusion_report.log
    """
}

