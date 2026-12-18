// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process TAXPASTA_MERGE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9b/9ba92ee7c5f355846a06069aec10f31b909da50e6254b9c79ded7cd32f4f8692/data'
        : 'community.wave.seqera.io/library/taxpasta_numpy_pandas_pandera_python:e9dcdbbb16431806'}"

    input:
    tuple val(meta), path(profiles)
    val profiler
    val format
    path taxonomy
    path samplesheet

    output:
    tuple val(meta), path("*.{tsv,csv,arrow,parquet,biom}"), emit: merged_profiles
    tuple val("${task.process}"), val('taxpasta'), eval('taxpasta --version'), emit: versions_taxpasta, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def taxonomy_option = taxonomy ? "--taxonomy ${taxonomy}" : ''
    def samplesheet_input = samplesheet ? "-s ${samplesheet}" : ''
    """
    taxpasta merge \\
        --profiler ${profiler} \\
        --output ${prefix}.${format} \\
        ${args} \\
        ${taxonomy_option} \\
        ${samplesheet_input} \\
        ${profiles}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.${format}
    """
}
