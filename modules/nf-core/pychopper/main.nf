// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PYCHOPPER {
    tag "$meta.id"
    label 'process_low'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0f/0f77a87b0b7d031846a60043cbc43cf75cd5b28a9778eb40e4c10fc83cc3aaac/data'
        : 'community.wave.seqera.io/library/pychopper_pandas_python_setuptools:1f9bebc3ef54f1f9'}"

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("*.out.fastq.gz"), emit: fastq
    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    tuple val("${task.process}"), val('pychopper'), val('2.7.10'), emit: versions_pychopper, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    pychopper \\
        ${args} \\
        -t ${task.cpus} \\
        ${fastq} \\
        ${prefix}.out.fastq

    gzip -f ${prefix}.out.fastq > ${prefix}.out.fastq.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.out.fastq.gz
    """
}
