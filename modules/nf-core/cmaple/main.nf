// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CMAPLE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2e/2ec3b9856a72a347fe51b96b1b3e1850c5e8570b7988c4d9258893f8767c61cc/data'
        : 'community.wave.seqera.io/library/cmaple:2.0.0--1fe692d6dea9b9c5'}"

    input:
    tuple val(meta), path(aln), path(newick)

    output:
    tuple val(meta), path("*.treefile"), emit: treefile
    tuple val(meta), path("*.log")     , emit: log
    tuple val("${task.process}"), val("cmaple"), eval('cmaple --help | grep -m1 -oE "[0-9]+(\\.[0-9]+)+"'), topic: versions, emit: versions_cmaple

    when:
    task.ext.when == null || task.ext.when

    script:
    def args             = task.ext.args ?: ''
    def prefix           = task.ext.prefix ?: "${meta.id}"
    def is_compressed    = aln.getExtension() == "gz"
    def aln_name         = is_compressed ? aln.getBaseName() : aln
    def uncompress_input = is_compressed ? "gzip -c -d ${aln} > ${aln_name}" : ''
    def tree_arg         = newick ? "-t ${newick}" : ""
    """
    $uncompress_input

    cmaple-aa \\
        $args \\
        -nt $task.cpus \\
        --prefix ${prefix} \\
        ${tree_arg} \\
        -aln $aln_name
    """

    stub:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    touch ${prefix}.treefile
    touch ${prefix}.log
    """
}
