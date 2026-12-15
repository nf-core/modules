// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_APPLYBQSR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        bqsr_table: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        output_format: List<String>?,
        gatk4_applybqsr_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.{bam,cram}"),
        index: file("*.{bai,csi,crai}"),
    )

    script:
    def args = gatk4_applybqsr_args ?: ''
    def args2 = samtools_args ?: ''
    prefix = output_prefix ?: id
    // default to cram output with crai index
    def file_type = output_format ? output_format[0] : 'cram'
    def index_format = output_format ? output_format[1] : 'crai'
    if ((file_type == 'bam' && index_format == 'crai') || (file_type == 'cram' && ['bai', 'csi'].contains(index_format))) {
        error("GATK4_APPLYBQSR: invalid index format '${index_format}' for '${file_type}' output.")
    }
    // GATK/htsjdk writes CRAM 3.1 by default (or 3.0), and only htsjdk 4.1+/5 can read those files back,
    // so GATK streams BAM to stdout and samtools does the cram conversion and indexing
    def samtools_view_args = file_type == 'cram' ? "--reference ${fasta} -C" : "-b"
    def output_file = "${prefix}.${file_type}##idx##${prefix}.${file_type}.${index_format}"
    def interval_command = intervals ? "--intervals ${intervals}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ApplyBQSR] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ApplyBQSR \\
        --input ${input} \\
        --output /dev/stdout \\
        --reference ${fasta} \\
        --bqsr-recal-file ${bqsr_table} \\
        ${interval_command} \\
        -OBI false \\
        --tmp-dir . \\
        ${args} | samtools view --write-index ${samtools_view_args} -o ${output_file} ${args2} -
    """

    stub:
    prefix = output_prefix ?: id
    // default to cram output with crai index
    def file_type = output_format ? output_format[0] : 'cram'
    def index_format = output_format ? output_format[1] : 'crai'
    if ((file_type == 'bam' && index_format == 'crai') || (file_type == 'cram' && ['bai', 'csi'].contains(index_format))) {
        error("GATK4_APPLYBQSR: invalid index format '${index_format}' for '${file_type}' output.")
    }
    """
    touch ${prefix}.${file_type}
    touch ${prefix}.${file_type}.${index_format}
    """
}
