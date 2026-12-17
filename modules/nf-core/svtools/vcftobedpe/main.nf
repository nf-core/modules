// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SVTOOLS_VCFTOBEDPE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/953fd2393fab15586aa661e6aefe25693c6982c7f9b9bd1ea364190ac99617c4/data'
        : 'community.wave.seqera.io/library/svtools:0.5.1--766674cff4e66df6'}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.bedpe"), emit: bedpe
    tuple val("${task.process}"), val('svtools'), eval("svtools --version |& sed 's/svtools //'"), emit: versions_svtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ""
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    svtools vcftobedpe \\
        $args \\
        --input $vcf \\
        --output ${prefix}.bedpe \\
        --tempdir ./tmp
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bedpe
    """
}
