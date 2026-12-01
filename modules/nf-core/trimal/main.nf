// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process TRIMAL {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fb/fb9c56127f0c15b65dc7d06b2a6c7072cb6b5907e7aa7f6fab005c47988da2bc/data'
        : 'community.wave.seqera.io/library/trimal:1.5.1--c4d8843e553f6663'}"

    input:
    tuple val(meta), path(aln)
    val out_format

    output:
    tuple val(meta), path("${prefix}.${out_extension}"), emit: trimal
    tuple val(meta), path("${prefix}.html")            , emit: summary, optional: true
    tuple val("${task.process}"), val('trimal'), eval("trimal --version | sed '2!d;s/trimAl v//;s/ .*//'"), emit: versions_trimal, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    out_extension = out_format ? out_format : "trimal"
    """
    trimal \\
        -in ${aln} \\
        -out ${prefix}.${out_extension} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    out_extension = out_format ? out_format : "trimal"
    """
    touch ${prefix}.${out_extension}
    touch ${prefix}.html
    """
}
