// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SVIM_ALIGNMENT {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b8/b835c87efc5a8b0377b4c0ceff243949b981219f04ed0c80c4ac7e4890b36826/data'
        : 'community.wave.seqera.io/library/svim:2.0.0--dc77c5a96b3971e4'}"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("*.vcf"), emit: vcf
    tuple val("${task.process}"), val('svim'), eval('svim --version | sed "s/^.*svim //; s/ .*//"'), emit: versions_svim, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export MPLCONFIGDIR=\$(mktemp -d)

    svim alignment \\
        ${args} \\
        ${prefix} \\
        ${bam} \\
        ${fasta}

    mv ${prefix}/variants.vcf ${prefix}.vcf

    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.vcf"
    """
}
