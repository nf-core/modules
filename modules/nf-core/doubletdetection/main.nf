// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DOUBLETDETECTION {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/45/450d3679cfc54fb7e18fc7d2cd7149f1c8a5b174310badb4bdf8578cb4a6f442/data'
        : 'community.wave.seqera.io/library/anndata_pip_pyarrow_python_pruned:28398cf9fcf08bda'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')

    output:
    tuple val(meta), path("${prefix}.h5ad")          , emit: h5ad
    tuple val(meta), path("${prefix}.parquet")       , emit: predictions
    tuple val(meta), path("${prefix}.scores.parquet"), emit: scores
    path "versions.yml"                              , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('doubletdetection.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}.parquet"
    touch "${prefix}.scores.parquet"

    cat <<-END_VERSIONS > versions.yml
    ${task.process}:
        python: \$(python3 -c 'from platform import python_version; print(python_version())')
        anndata: \$(python3 -c 'from importlib.metadata import version; print(version("anndata"))')
        doubletdetection: \$(python3 -c 'from importlib.metadata import version; print(version("doubletdetection"))')
        pyarrow: \$(python3 -c 'from importlib.metadata import version; print(version("pyarrow"))')
    END_VERSIONS
    """
}
