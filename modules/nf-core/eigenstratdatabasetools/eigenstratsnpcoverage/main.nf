// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process EIGENSTRATDATABASETOOLS_EIGENSTRATSNPCOVERAGE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6e/6eae33dd4cde18071b690581291d4fc298dae749c107ed48a26b8409323a56e2/data'
        : 'community.wave.seqera.io/library/eigenstratdatabasetools:1.1.0--994939c817af2b8b'}"

    input:
    tuple val(meta), path(geno), path(snp), path(ind)

    output:
    tuple val(meta), path("*.tsv")                                                                                                                      , emit: tsv
    tuple val(meta), path("*.json")                                                                                                                     , emit: json
    tuple val("${task.process}"), val('eigenstratdatabasetools'), eval("eigenstrat_snp_coverage --version 2>&1 | sed 's/^.*eigenstrat_snp_coverage //'"), emit: versions_eigenstratdatabasetools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    eigenstrat_snp_coverage \\
        $args \\
        --genoFn ${geno} \\
        --snpFn ${snp} \\
        --indFn ${ind} \\
        --json ${prefix}.json \\
        --Output ${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    touch ${prefix}.json
    """
}
