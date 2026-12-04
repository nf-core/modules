// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process JELLYFISH_DUMP {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0f/0ffa441a7ade1485b759a6d5ca347e42677bf4739f955a4cebc44075286e7fd5/data'
        : 'community.wave.seqera.io/library/kmer-jellyfish:2.3.1--bd21cc04a1c640af'}"

    input:
    tuple val(meta), path(jf)

    output:
    tuple val(meta), path("${prefix}.${extension}"), emit: output
    tuple val("${task.process}"), val("jellyfish"), eval("jellyfish --version |& sed '1!d;s/jellyfish //'"), topic: versions, emit: versions_jellyfish

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    extension = args.contains("-c") ? "txt" : "fa"
    """
    jellyfish \\
        dump \\
        ${args} \\
        ${jf} > ${prefix}.${extension}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    extension = args.contains("-c") ? "txt" : "fa"
    """
    touch ${prefix}.${extension}
    """
}
