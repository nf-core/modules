// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KRAKENTOOLS_EXTRACTKRAKENREADS {

    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/49501c4694be64bbad1e2e71ce2efc4e4d0340869c96551aea61ecf590ee7027/data'
        : 'community.wave.seqera.io/library/krakentools:1.2.1--4ad447641ec1da1d'}"

    input:
    val taxid // Separated by spaces
    tuple val(meta), path(classified_reads_assignment), path(classified_reads_fastq), path(report)

    output:
    tuple val(meta), path("${prefix}.extracted_kraken2_read{,_1,_2}.${extension}.gz"), emit: extracted_kraken2_reads
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('krakentools'), val('1.2.1'), topic: versions, emit: versions_krakentools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    extension = args.contains("--fastq-output") ? "fastq" : "fasta"
    def input_reads_command = meta.single_end ? "-s \"${classified_reads_fastq.name}\"" : "-s1 \"${classified_reads_fastq[0].name}\" -s2 \"${classified_reads_fastq[1].name}\""
    def output_reads_command = meta.single_end ? "-o \"${prefix}.extracted_kraken2_read.${extension}\"" : "-o \"${prefix}.extracted_kraken2_read_1.${extension}\" -o2 \"${prefix}.extracted_kraken2_read_2.${extension}\""
    def report_option = report ? "-r \"${report.name}\"" : ""

    """
    extract_kraken_reads.py \\
        ${args} \\
        -t ${taxid} \\
        -k "${classified_reads_assignment.name}" \\
        ${report_option} \\
        ${input_reads_command} \\
        ${output_reads_command}

    gzip -n "${prefix}".extracted_kraken2_read*."${extension}"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    extension = args.contains("--fastq-output") ? "fastq" : "fasta"

    """
    if [ "${meta.single_end}" == "true" ]; then
        echo "" | gzip > "${prefix}.extracted_kraken2_read.${extension}.gz"
    else
        echo "" | gzip > "${prefix}.extracted_kraken2_read_1.${extension}.gz"
        echo "" | gzip > "${prefix}.extracted_kraken2_read_2.${extension}.gz"
    fi
    """
}
