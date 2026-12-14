// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PRESTO_MASKPRIMERS {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3b/3b9062f695043fa77de5e7e5e43c1b55693cae6d9610d9c3e28bef58aef08dad/data'
        : 'community.wave.seqera.io/library/presto:0.7.9--8b5f4848272f2d56'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(primers)
    val mode
    val length

    output:
    tuple val(meta), path("${prefix}_primers-pass.{fastq,fasta}.gz"), emit: reads, optional: true
    tuple val(meta), path("${prefix}_command_log.txt"), emit: logs
    tuple val(meta), path("${prefix}_table.tab"), emit: log_tab
    tuple val("${task.process}"), val('presto'), eval('MaskPrimers.py --version | grep -o "[0-9][0-9.]*" | head -n 1'), emit: versions_presto, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: '-f ID PRIMER PRSTART'
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(mode in ['align', 'score', 'extract'])) {
        error("Invalid MaskPrimers mode: ${mode}")
    }
    if (mode != 'extract' && !primers) {
        error("MaskPrimers ${mode} requires a primer FASTA file")
    }
    if (mode == 'extract' && (!(length instanceof Number) || length <= 0 || length != length.intValue())) {
        error('MaskPrimers extract requires a positive integer length')
    }
    def mode_args = mode == 'extract' ? "--len ${length}" : "-p \"${primers}\""
    """
    MaskPrimers.py ${mode} \\
        -s "${reads}" \\
        ${mode_args} \\
        ${args} \\
        --outname "${prefix}" \\
        --log "${prefix}_primers.log" \\
        --gzip-output \\
        --nproc ${task.cpus} \\
        > "${prefix}_command_log.txt"

    ParseLog.py \\
        -l "${prefix}_primers.log" \\
        ${args2} \\
        --outname "${prefix}"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def extension = reads.name.replaceFirst(/\.gz$/, '').tokenize('.').last()
    def format = extension in ['fa', 'fasta', 'fna'] || args.tokenize().contains('--fasta') ? 'fasta' : 'fastq'
    """
    echo "" | gzip > "${prefix}_primers-pass.${format}.gz"
    touch "${prefix}_command_log.txt" \\
          "${prefix}_table.tab"
    """
}
