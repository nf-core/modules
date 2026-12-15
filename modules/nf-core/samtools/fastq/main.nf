// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_FASTQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: Path,
        interleave: Boolean,
        samtools_fastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*_[12].fastq.gz", optional: true),
        interleaved: file("*_interleaved.fastq", optional: true),
        singleton: file("*_singleton.fastq.gz", optional: true),
        other: file("*_other.fastq.gz", optional: true),
    )

    script:
    def args = samtools_fastq_args ?: ''
    def prefix = output_prefix ?: id
    def output = interleave && !single_end
        ? "> ${prefix}_interleaved.fastq"
        : single_end
            ? "-1 ${prefix}_1.fastq.gz -s ${prefix}_singleton.fastq.gz"
            : "-1 ${prefix}_1.fastq.gz -2 ${prefix}_2.fastq.gz -s ${prefix}_singleton.fastq.gz"
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        fastq \\
        ${args} \\
        --threads ${task.cpus - 1} \\
        -0 ${prefix}_other.fastq.gz \\
        ${input} \\
        ${output}
    """

    stub:
    def prefix = output_prefix ?: id
    def output_command = interleave && !single_end
        ? "touch ${prefix}_interleaved.fastq"
        : single_end
            ? "echo | bgzip -c > ${prefix}_1.fastq.gz && echo | bgzip -c > ${prefix}_singleton.fastq.gz"
            : "echo | bgzip -c > ${prefix}_1.fastq.gz && echo | bgzip -c > ${prefix}_2.fastq.gz && echo | bgzip -c > ${prefix}_singleton.fastq.gz"
    def other_command = "echo | bgzip -c > ${prefix}_other.fastq.gz"
    """
    ${output_command}
    ${other_command}
    """
}
