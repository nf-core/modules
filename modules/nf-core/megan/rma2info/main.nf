// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MEGAN_RMA2INFO {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/563a7dd35c74770442ae1f24cdc8690785ec8095678c9a1e05806ea7f6727746/data'
        : 'community.wave.seqera.io/library/megan:6.25.10--6b40a93d6c97121b'}"

    input:
    tuple val(meta), path(rma6)
    val(megan_summary)

    output:
    tuple val(meta), path("*.txt.gz"), emit: txt
    tuple val(meta), path("*.megan") , emit: megan_summary, optional: true
    tuple val("${task.process}"), val('megan'), eval("rma2info 2>&1 | sed -n 's/.*version \\([^,]*\\).*/\\1/p'"), emit: versions_megan, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def summary = megan_summary ? "-es ${prefix}.megan" : ""
    """
    rma2info \\
        -i ${rma6} \\
        -o ${prefix}.txt.gz \\
        ${summary} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.txt.gz
    touch ${prefix}.megan
    """
}
