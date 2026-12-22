// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SAM2LCA_ANALYZE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/83/8386f40985ba74e9a07aed80951c37b9b0a254b1745f24bd66bd3d74126719d7/data'
        : 'community.wave.seqera.io/library/sam2lca_setuptools:4bdee2589d1f80ec'}"

    input:
    tuple val(meta), path(bam), path(bai)
    path(database)

    output:
    tuple val(meta), path("*.csv")  , emit: csv
    tuple val(meta), path("*.json") , emit: json
    tuple val(meta), path("*.bam")  , emit: bam     , optional: true
    tuple val("${task.process}"), val('sam2lca'), eval("sam2lca --version | sed 's/.*version //'"), topic: versions, emit: versions_sam2lca

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def make_db = database ? "" : "mkdir sam2lca_db"
    def database_path = database ? "${database}" : "sam2lca_db"
    """
    $make_db
    sam2lca \\
        -d $database_path \\
        analyze \\
        $args \\
        -o ${prefix} \\
        $bam
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.csv
    touch ${prefix}.json
    """
}
