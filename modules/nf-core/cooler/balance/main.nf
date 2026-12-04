// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process COOLER_BALANCE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fc/fc3570be6a06b38cdd60305c397314f6b00cce46affd6279a15dbc3760d43807/data'
        : 'community.wave.seqera.io/library/cooler:0.12.1--247eaac1159e861e'}"

    input:
    tuple val(meta), path(cool), val(resolution)

    output:
    tuple val(meta), path("${prefix}.${extension}"), emit: cool
    tuple val("${task.process}"), val('cooler'), eval('cooler --version 2>&1 | sed "s/cooler, version //"'), emit: versions_cooler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = resolution ? "::/resolutions/$resolution" : ""
    extension = cool.getExtension()
    if ("$cool" == "${prefix}.${extension}") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    cp ${cool} ${prefix}.${extension}

    cooler balance \\
        $args \\
        -p ${task.cpus} \\
        ${prefix}.${extension}${suffix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = resolution ? "::/resolutions/$resolution" : ""
    extension = cool.getExtension()
    def creation_cmd = suffix.endsWith(".gz") ? "echo '' | gzip -c >" : "touch"
    """
    ${creation_cmd} ${prefix}.${extension}${suffix}
    """
}
