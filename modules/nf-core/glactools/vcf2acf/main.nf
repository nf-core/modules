// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GLACTOOLS_VCF2ACF {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/70/7082b7f71c07826d260d6be1825f37c327fecf8d3f01e60b93095eb5a595c644/data'
        : 'community.wave.seqera.io/library/glactools:1.0.12--e29d5de6ac792def'}"

    input:
    tuple val(meta), path(vcf)
    tuple val(meta2), path(fai)
    tuple val(meta3), path(epo), path(epo_tbi)

    output:
    tuple val(meta), path("*.acf.gz"), emit: acf
    tuple val(meta), path("*.log")   , emit: log
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('glactools'), val('1.0.12'), emit: versions_glactools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def epo_arg = epo ? "--epo ${epo}" : ''
    """
    glactools \\
        vcf2acf \\
        ${args} \\
        --fai ${fai} \\
        ${epo_arg} \\
        ${vcf} \\
        ${meta.id} \\
        > ${prefix}.acf.gz \\
        2> >(tee ${prefix}.log >&2)
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.acf.gz
    touch ${prefix}.log
    """
}
