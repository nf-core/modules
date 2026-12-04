// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FASTAWINDOWS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/12/1252d09afa4eb77fbc9d87c12090324f535e78dec549b76a492060a3f91f4225/data'
        : 'community.wave.seqera.io/library/fasta_windows:0.4.1--4f5b5852fc1497c2'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("fw_out/*_freq_windows.tsv")    , emit: freq
    tuple val(meta), path("fw_out/*_mononuc_windows.tsv") , emit: mononuc
    tuple val(meta), path("fw_out/*_dinuc_windows.tsv")   , emit: dinuc
    tuple val(meta), path("fw_out/*_trinuc_windows.tsv")  , emit: trinuc
    tuple val(meta), path("fw_out/*_tetranuc_windows.tsv"), emit: tetranuc
    tuple val("${task.process}"), val('fasta_windows'), eval('fasta_windows --version | cut -d" " -f3'), emit: versions_fasta_windows, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    rm -rf fw_out
    env RAYON_NUM_THREADS=$task.cpus \\
    fasta_windows \\
        $args \\
        --fasta $fasta \\
        --output ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p fw_out

    touch fw_out/${prefix}_freq_windows.tsv
    touch fw_out/${prefix}_mononuc_windows.tsv
    touch fw_out/${prefix}_dinuc_windows.tsv
    touch fw_out/${prefix}_trinuc_windows.tsv
    touch fw_out/${prefix}_tetranuc_windows.tsv
    """
}
