// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUTADAPT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        cutadapt_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.trim.fastq.gz'),
        log: file('*.log'),
    )

    script:
    def args = cutadapt_args ?: ''
    def prefix = output_prefix ?: id
    def trimmed = single_end ? "-o ${prefix}.trim.fastq.gz" : "-o ${prefix}_1.trim.fastq.gz -p ${prefix}_2.trim.fastq.gz"
    """
    cutadapt \\
        --cores ${task.cpus} \\
        ${args} \\
        ${trimmed} \\
        ${reads.join(' ')} \\
        > ${prefix}.cutadapt.log
    """

    stub:
    def prefix = output_prefix ?: id
    def output_command = ''
    if (single_end) {
        output_command = "echo '' | gzip > ${prefix}.trim.fastq.gz ;"
    }
    else {
        output_command = "echo '' | gzip > ${prefix}_1.trim.fastq.gz ;"
        output_command += "echo '' | gzip > ${prefix}_2.trim.fastq.gz ;"
    }
    """
    ${output_command}
    touch ${prefix}.cutadapt.log
    """
}
