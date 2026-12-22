// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HYPHY_RELAX {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/45/45a9a23ab0bc18fd49d5b0f8247dac0812d07a8b9b6ce18bcfd185cb6b533b71/data'
        : 'community.wave.seqera.io/library/hyphy:2.5.104--35eae895c7a8f7bb'}"

    input:
    tuple val(meta), path(alignment), path(tree), val(test_label)

    output:
    tuple val(meta), path("*.json"), emit: json
    tuple val(meta), path("*_output.txt"), emit: log
    tuple val("${task.process}"), val('hyphy'), eval("hyphy --version | sed -E 's/.*HYPHY ([0-9]+[.][0-9]+[.][0-9]+).*/\\1/'"), topic: versions, emit: versions_hyphy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    hyphy relax \\
        CPU=${task.cpus} \\
        --alignment ${alignment} \\
        --tree ${tree} \\
        --test ${test_label} \\
        --output ${prefix}_RELAX.json \\
        ${args} \\
        > ${prefix}_RELAX_output.txt
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}_RELAX.json
    touch ${prefix}_RELAX_output.txt
    """
}
