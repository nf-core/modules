// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DEDUPRS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/74/74aa9587ce8ddbd0d0d9c826e86ab770bbeffdf206f533deaccc1db6ee49c2d0/data'
        : 'community.wave.seqera.io/library/dedup-rs:1.0.0--f16783f777d8a4d4'}"

    input:
    tuple val(meta), path(input)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam, optional: true
    tuple val(meta), path("${prefix}.cram"), emit: cram, optional: true
    tuple val(meta), path("${prefix}.dedup.json"), emit: json
    tuple val(meta), path("${prefix}.hist"), emit: hist
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('dedup-rs'), eval("dedup-rs --version | sed 's/^dedup-rs //'"), topic: versions, emit: versions_deduprs

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "--reference ${fasta}" : ''
    // dedup-rs writes CRAM for CRAM input and BAM for SAM or BAM input
    def extension = input.extension == 'cram' ? 'cram' : 'bam'
    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    dedup-rs \\
        --input ${input} \\
        --output deduprs \\
        --threads ${task.cpus - 1} \\
        ${reference} \\
        ${args}

    mv deduprs/*_rmdup.${extension} "${prefix}.${extension}"
    mv deduprs/*.dedup.json "${prefix}.dedup.json"
    mv deduprs/*.hist "${prefix}.hist"
    mv deduprs/*.log "${prefix}.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def extension = input.extension == 'cram' ? 'cram' : 'bam'
    """
    echo ${args}

    touch "${prefix}.${extension}"
    touch "${prefix}.dedup.json"
    touch "${prefix}.hist"
    touch "${prefix}.log"
    """
}
