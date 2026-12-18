// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KRAKENUNIQ_BUILD {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/5294881f21c8782e4a0c0a2dcfbd22b19f6ae88b34196380957f2bdbfd67976c/data'
        : 'community.wave.seqera.io/library/krakenuniq:1.0.4--f84f95cc104eaa65'}"

    input:
    tuple val(meta), path(custom_library_dir, stageAs: "library/*"), path(custom_taxonomy_dir, stageAs: "taxonomy/*"), path(custom_seqid2taxid, stageAs: 'seqid2taxid.map')
    val keep_intermediate

    output:
    tuple val(meta), path("${prefix}/"), emit: db
    tuple val("${task.process}"), val('krakenuniq'), eval("krakenuniq --version | sed '1!d;s/KrakenUniq version //'"), emit: versions_krakenuniq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def run_cleanup = keep_intermediate ? "" : """
    find -L ${prefix} -type f \\
        -not -name "*.kdb" \\
        -not -name "*idx" \\
        -not -name "taxDB" \\
        -not -name "*.counts" \\
        -delete && \\
    find -type d -empty -delete
    """

    """
    mkdir ${prefix} && cp -r library taxonomy ${custom_seqid2taxid} ${prefix}

    krakenuniq-build \\
        ${args} \\
        --threads ${task.cpus} \\
        --db ${prefix}

    rm -r ${prefix}/{library,taxonomy,${custom_seqid2taxid}}
    ${run_cleanup}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}/
    touch ${prefix}/database-build.log
    touch ${prefix}/database.idx
    touch ${prefix}/database.jdb
    touch ${prefix}/database.kdb
    touch ${prefix}/database.kdb.counts
    touch ${prefix}/database.kraken.tsv
    touch ${prefix}/database.report.tsv
    """
}
