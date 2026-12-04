// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MACREL_CONTIGS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/9506f49ed817837db5cb7ed0f7766e938b3bc171c21ae14e6f6c5906ec06f3b7/data'
        : 'community.wave.seqera.io/library/macrel_pyrodigal_python:d61c23c9df3a0e47'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*/*.smorfs.faa.gz")  , emit: smorfs
    tuple val(meta), path("*/*.all_orfs.faa.gz"), emit: all_orfs
    tuple val(meta), path("*/*.prediction.gz")  , emit: amp_prediction
    tuple val(meta), path("*/*.md")             , emit: readme_file
    tuple val(meta), path("*/*_log.txt")        , emit: log_file
    tuple val("${task.process}"), val("macrel"), eval("macrel --version | sed 's/macrel //'"), emit: versions_macrel, topic: versions
    tuple val("${task.process}"), val("pyrodigal"), eval("pyrodigal --version | sed 's/pyrodigal v//'"), emit: versions_pyrodigal, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    macrel contigs \\
        ${args} \\
        --fasta ${fasta} \\
        --output ${prefix}/ \\
        --tag ${prefix} \\
        --log-file ${prefix}/${prefix}_log.txt \\
        --threads ${task.cpus}

    gzip --no-name ${prefix}/*.faa
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}

    touch ${prefix}/${prefix}_log.txt
    echo "" | gzip > ${prefix}/${prefix}.smorfs.faa.gz
    echo "" | gzip > ${prefix}/${prefix}.all_orfs.faa.gz
    echo "" | gzip > ${prefix}/${prefix}.prediction.gz
    touch ${prefix}/${prefix}.md
    """
}
