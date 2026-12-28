// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GRACER_ANNOTATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/40/400fff966fc73fe935ef1409f4ad2fec36f439b5c01dded691f297b8ef98e568/data'
        : 'community.wave.seqera.io/library/blast_gracer_igblast:9b74f67e23c839f3'}"

    input:
    tuple val(meta), path(sequences)
    tuple val(meta2), path(db)
    val(output_format)

    output:
    tuple val(meta), path("${prefix}.${suffix}"), emit: airr
    tuple val(meta), path("${prefix}.${suffix}.gracer.yml"), emit: record
    tuple val("${task.process}"), val('gracer'), eval('gracer --version'), topic: versions, emit: versions_gracer

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // gracer takes the output format from the --outfile extension.
    suffix = output_format ?: 'tsv'
    if (!(suffix in ['tsv', 'tsv.gz', 'csv', 'csv.gz', 'parquet'])) {
        error("GRACER_ANNOTATE: output_format must be tsv, tsv.gz, csv, csv.gz or parquet, not '${suffix}'")
    }
    """
    # Point gracer at the staged database. numba caches compiled code beside
    # the package by default, which is read-only in a container.
    export GRACER_DB_DIR="\$PWD/${db}"
    export NUMBA_CACHE_DIR="\$PWD/numba_cache"

    gracer annotate \\
        ${args} \\
        --ncpu ${task.cpus} \\
        --outfile ${prefix}.${suffix} \\
        ${sequences}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = output_format ?: 'tsv'
    def create_output = suffix.endsWith('.gz') ? "echo '' | gzip > ${prefix}.${suffix}" : "touch ${prefix}.${suffix}"
    """
    echo ${args}

    ${create_output}
    touch ${prefix}.${suffix}.gracer.yml
    """
}
