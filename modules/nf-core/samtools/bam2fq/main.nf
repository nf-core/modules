// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_BAM2FQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputbam: Path,
        split: Boolean,
        samtools_bam2fq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.fq.gz"),
    )

    script:
    def args = samtools_bam2fq_args ?: ''
    def prefix = output_prefix ?: id

    if (split) {
        """
        samtools \\
            bam2fq \\
            ${args} \\
            -@ ${task.cpus} \\
            -1 ${prefix}_1.fq.gz \\
            -2 ${prefix}_2.fq.gz \\
            -0 ${prefix}_other.fq.gz \\
            -s ${prefix}_singleton.fq.gz \\
            ${inputbam}
        """
    }
    else {
        """
        samtools \\
            bam2fq \\
            ${args} \\
            -@ ${task.cpus} \\
            ${inputbam} | bgzip > ${prefix}_interleaved.fq.gz
        """
    }

    stub:

    def prefix = output_prefix ?: id
    def bgzip_command_1 = "echo | bgzip -c > ${prefix}_1.fq.gz"
    def bgzip_command_2 = "echo | bgzip -c > ${prefix}_2.fq.gz"
    def bgzip_command_other = "echo | bgzip -c > ${prefix}_other.fq.gz"
    def bgzip_command_singleton = "echo | bgzip -c > ${prefix}_singleton.fq.gz"
    def bgzip_command_interleaved = "echo | bgzip -c > ${prefix}_interleaved.fq.gz"

    if (split) {
        """
        ${bgzip_command_1}
        ${bgzip_command_2}
        ${bgzip_command_other}
        ${bgzip_command_singleton}
        """
    }
    else {
        """
        ${bgzip_command_interleaved}
        """
    }
}
