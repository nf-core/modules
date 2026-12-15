// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKEN2_KRAKEN2 {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        save_output_fastqs: Boolean,
        save_reads_assignment: Boolean,
        kraken2_kraken2_args: String?,
        pigz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        classified_reads_fastq: files("${prefix}.classified*.fastq.gz", optional: true),
        unclassified_reads_fastq: files("${prefix}.unclassified*.fastq.gz", optional: true),
        classified_reads_assignment: file("${prefix}.kraken2.classifiedreads.txt", optional: true),
        report: file("${prefix}.kraken2.report.txt"),
    )

    script:
    def args = kraken2_kraken2_args ?: ''
    def args2 = pigz_args ?: ''
    prefix = output_prefix ?: id
    def paired = single_end ? "" : "--paired"
    def classified = single_end ? "${prefix}.classified.fastq" : "${prefix}.classified#.fastq"
    def unclassified = single_end ? "${prefix}.unclassified.fastq" : "${prefix}.unclassified#.fastq"
    def classified_option = save_output_fastqs ? "--classified-out \"${classified}\"" : ""
    def unclassified_option = save_output_fastqs ? "--unclassified-out \"${unclassified}\"" : ""
    def readclassification_option = save_reads_assignment ? "--output \"${prefix}.kraken2.classifiedreads.txt\"" : "--output /dev/null"
    def output_fastqs = single_end ? "\"${prefix}\".{classified,unclassified}.fastq" : "\"${prefix}\".{classified,unclassified}_{1,2}.fastq"
    def compress_reads_command = save_output_fastqs ? "pigz -n -p ${task.cpus} ${args2} ${output_fastqs}" : ""
    def read_files = reads
    def reads_option = read_files.collect { read -> "\"${read.name}\"" }.join(' ')
    def output_fastq_prefixes = ["${prefix}.classified", "${prefix}.unclassified"]
    if (save_output_fastqs && read_files.any { read -> output_fastq_prefixes.any { fastq_prefix -> read.name.startsWith(fastq_prefix) } }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    kraken2 \\
        --db "${db.name}" \\
        --threads ${task.cpus} \\
        --report "${prefix}.kraken2.report.txt" \\
        ${unclassified_option} \\
        ${classified_option} \\
        ${readclassification_option} \\
        ${paired} \\
        ${args} \\
        ${reads_option}

    ${compress_reads_command}
    """

    stub:
    prefix = output_prefix ?: id
    def output_fastqs = single_end ? "\"${prefix}\".{classified,unclassified}.fastq.gz" : "\"${prefix}\".{classified,unclassified}_{1,2}.fastq.gz"
    def read_files = reads
    def output_fastq_prefixes = ["${prefix}.classified", "${prefix}.unclassified"]
    if (save_output_fastqs && read_files.any { read -> output_fastq_prefixes.any { fastq_prefix -> read.name.startsWith(fastq_prefix) } }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch "${prefix}.kraken2.report.txt"
    if [ "${save_output_fastqs}" == "true" ]; then
        for fastq in ${output_fastqs}; do
            echo "" | gzip > "\$fastq"
        done
    fi
    if [ "${save_reads_assignment}" == "true" ]; then
        touch "${prefix}.kraken2.classifiedreads.txt"
    fi
    """
}
