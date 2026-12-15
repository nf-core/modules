// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENTOOLS_EXTRACTKRAKENREADS {

    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        taxid: String,
        classified_reads_assignment: Path,
        classified_reads_fastq: List<Path>,
        report: Path?,
        krakentools_extractkrakenreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        extracted_kraken2_reads: files("${prefix}.extracted_kraken2_read*.${extension}.gz"),
    )

    script:
    def args = krakentools_extractkrakenreads_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--fastq-output") ? "fastq" : "fasta"
    def input_reads_command = single_end ? "-s \"${classified_reads_fastq[0].name}\"" : "-s1 \"${classified_reads_fastq[0].name}\" -s2 \"${classified_reads_fastq[1].name}\""
    def output_reads_command = single_end ? "-o \"${prefix}.extracted_kraken2_read.${extension}\"" : "-o \"${prefix}.extracted_kraken2_read_1.${extension}\" -o2 \"${prefix}.extracted_kraken2_read_2.${extension}\""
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
    def args = krakentools_extractkrakenreads_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--fastq-output") ? "fastq" : "fasta"

    """
    if [ "${single_end}" == "true" ]; then
        echo "" | gzip > "${prefix}.extracted_kraken2_read.${extension}.gz"
    else
        echo "" | gzip > "${prefix}.extracted_kraken2_read_1.${extension}.gz"
        echo "" | gzip > "${prefix}.extracted_kraken2_read_2.${extension}.gz"
    fi
    """
}
