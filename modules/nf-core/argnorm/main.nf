// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ARGNORM {
    tag "${meta.id}"
    label 'process_low'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/df/df10ca0ccc925a990be2b7ef96e86056ca061548048568e16621ec2bff5997f1/data'
        : 'community.wave.seqera.io/library/argnorm:1.1.0--569e59267184a04e'}"

    input:
    tuple val(meta), path(input_tsv)
    val tool
    val db

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('argnorm'), eval('argnorm --version'), emit: versions_argnorm, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args   ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def db_args = db ? "--db ${db}" : ""
    if (!tool) {
        error('Tool not provided.')
    }
    if ((tool in ["abricate"]) && !db) {
        error("${tool} requires a database but <db> not provided.")
    }

    """
    argnorm \\
        ${tool} \\
        -i ${input_tsv} \\
        -o ${prefix} \\
        ${db_args} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (!tool) {
        error('Tool not provided.')
    }
    if ((tool in ["abricate"]) && !db) {
        error("${tool} requires a database but <db> not provided.")
    }

    """
    touch ${prefix}
    """
}
