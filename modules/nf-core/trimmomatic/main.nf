// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRIMMOMATIC {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        trimmomatic_args: String?,
        trimmomatic_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        trimmed_reads: files("*.paired.trim*.fastq.gz"),
        unpaired_reads: files("*.unpaired.trim_*.fastq.gz", optional: true),
        trim_log: file("*_trim.log"),
        out_log: file("*_out.log"),
        summary: file("*.summary"),
    )

    script:
    def args = trimmomatic_args ?: ''
    def prefix = output_prefix ?: id
    def trimmed = single_end ? "SE" : "PE"
    // HACK to avoid unpaired and paired in the trimmed_reads output
    def output = single_end
        ? "${prefix}.SE.paired.trim.fastq.gz"
        : "${prefix}.paired.trim_1.fastq.gz ${prefix}.unpaired.trim_1.fastq.gz ${prefix}.paired.trim_2.fastq.gz ${prefix}.unpaired.trim_2.fastq.gz"
    def qual_trim = trimmomatic_args2 ?: ''
    """
    trimmomatic \\
        ${trimmed} \\
        -threads ${task.cpus} \\
        -trimlog ${prefix}_trim.log \\
        -summary ${prefix}.summary \\
        ${reads.join(' ')} \\
        ${output} \\
        ${qual_trim} \\
        ${args} 2>| >(tee ${prefix}_out.log >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    def output_command = ''

    if (single_end) {
        output_command = "echo '' | gzip > ${prefix}.SE.paired.trim.fastq.gz"
    }
    else {
        output_command = "echo '' | gzip > ${prefix}.paired.trim_1.fastq.gz\n"
        output_command += "echo '' | gzip > ${prefix}.paired.trim_2.fastq.gz\n"
        output_command += "echo '' | gzip > ${prefix}.unpaired.trim_1.fastq.gz\n"
        output_command += "echo '' | gzip > ${prefix}.unpaired.trim_2.fastq.gz"
    }

    """
    ${output_command}
    touch ${prefix}.summary
    touch ${prefix}_trim.log
    touch ${prefix}_out.log
    """
}
