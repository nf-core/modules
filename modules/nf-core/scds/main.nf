// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SCDS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b0/b0b08011c1ce03e60d8912991259eed29fe6fc8501ad131dfe3e6c1a259c434f/data'
        : 'community.wave.seqera.io/library/bioconductor-scds_xgboost:7a1c360d56d80766'}"

    input:
    tuple val(meta), path(rds)

    output:
    tuple val(meta), path("*.rds"), emit: rds
    tuple val(meta), path("*.csv"), emit: predictions
    path "versions.yml"           , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${rds}" == "${prefix}.rds") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    template 'scds.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${rds}" == "${prefix}.rds") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.rds
    touch ${prefix}.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r: \$(R --version | grep -oP "\\d+\\.\\d+\\.\\d+")
        scds: \$(Rscript -e "library(scds); cat(as.character(packageVersion('scds')), '\\n', sep='')")
        singlecellexperiment: \$(Rscript -e "library(SingleCellExperiment); cat(as.character(packageVersion('SingleCellExperiment')), '\\n', sep='')")
    END_VERSIONS
    """
}
