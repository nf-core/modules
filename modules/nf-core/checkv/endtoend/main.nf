// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CHECKV_ENDTOEND {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/db/db42ac5036533feb8a4fc70ee914c9b46679401f61c607a52fe71627d10fc29e/data'
        : 'community.wave.seqera.io/library/checkv_diamond:4a96e11122b987fa'}"

    input:
    tuple val(meta), path(fasta)
    path db

    output:
    tuple val(meta), path ("${prefix}/quality_summary.tsv") , emit: quality_summary
    tuple val(meta), path ("${prefix}/completeness.tsv")    , emit: completeness
    tuple val(meta), path ("${prefix}/contamination.tsv")   , emit: contamination
    tuple val(meta), path ("${prefix}/complete_genomes.tsv"), emit: complete_genomes
    tuple val(meta), path ("${prefix}/proviruses.fna")      , emit: proviruses
    tuple val(meta), path ("${prefix}/viruses.fna")         , emit: viruses
    tuple val("${task.process}"), val("checkv"), eval("checkv -h 2>&1 | sed '1!d;s/^.*CheckV v//;s/:.*//'"), topic: versions, emit: versions_checkv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    checkv \\
        end_to_end \\
        $args \\
        -t $task.cpus \\
        -d $db \\
        $fasta \\
        $prefix
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"

    """
    mkdir -p ${prefix}
    touch ${prefix}/quality_summary.tsv
    touch ${prefix}/completeness.tsv
    touch ${prefix}/contamination.tsv
    touch ${prefix}/complete_genomes.tsv
    touch ${prefix}/proviruses.fna
    touch ${prefix}/viruses.fna
    """
}
