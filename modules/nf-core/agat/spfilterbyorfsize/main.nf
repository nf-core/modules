// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process AGAT_SPFILTERBYORFSIZE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/77161414e3243e8253a00a7f264413065fe8c70cafd5d7992b643d25b52cbdcf/data'
        : 'community.wave.seqera.io/library/agat:1.7.0--6fb9845aa9cb1a2a'}"

    input:
    tuple val(meta), path(gxf)
    path config

    output:
    tuple val(meta), path("*.passed.gff"), emit: passed_gff
    tuple val(meta), path("*.failed.gff"), emit: failed_gff
    tuple val("${task.process}"), val('agat'), eval("agat --version | sed 's/v//'"), topic: versions, emit: versions_agat

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args   ?: ''
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def config_arg  = config ? "-c ${config}" : ''
    if( "${gxf}" in [ "${prefix}.passed.gff", "${prefix}.failed.gff" ] ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    agat_sp_filter_by_ORF_size.pl \\
        -g ${gxf} \\
        ${args} \\
        ${config_arg} \\
        -o ${prefix}

    mv \\
        ${prefix}_NOT* \\
        "${prefix}.failed.gff"

    mv \\
        ${prefix}_* \\
        "${prefix}.passed.gff"
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if( "${gxf}" in [ "${prefix}.passed.gff", "${prefix}.failed.gff" ] ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.passed.gff
    touch ${prefix}.failed.gff
    """
}
