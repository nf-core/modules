// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MASHMAP {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b7/b78a96da37d8009c84ea0a5e6fbdf21e88b2451fca4ca88f930cc87d13024752/data'
        : 'community.wave.seqera.io/library/mashmap:3.1.3--e0e8d1cee670f1fc'}"

    input:
    tuple val(meta), path(fasta)
    tuple val(meta2), path(reference)

    output:
    tuple val(meta), path("*.paf"), emit: paf
    tuple val("${task.process}"), val("mashmap"), eval("mashmap --version 2>&1"), emit: versions_mashmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mashmap -q ${fasta} \\
        -r ${reference} \\
        -t ${task.cpus} \\
        -o ${prefix}.paf \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.paf
    """
}
