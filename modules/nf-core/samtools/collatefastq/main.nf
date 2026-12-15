// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_COLLATEFASTQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: Path,
        fasta: Path?,
        fai: Path?,
        interleave: Boolean,
        samtools_collatefastq_args: String?,
        samtools_collatefastq_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*_{1,2}.fq.gz", optional: true),
        fastq_interleaved: file("*_interleaved.fq", optional: true),
        fastq_other: file("*_other.fq.gz"),
        fastq_singleton: file("*_singleton.fq.gz", optional: true),
    )

    script:
    def args = samtools_collatefastq_args ?: ''
    def args2 = samtools_collatefastq_args2 ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""
    def output = interleave && !single_end
        ? "> ${prefix}_interleaved.fq"
        : single_end
            ? "-1 ${prefix}_1.fq.gz -s ${prefix}_singleton.fq.gz"
            : "-1 ${prefix}_1.fq.gz -2 ${prefix}_2.fq.gz -s ${prefix}_singleton.fq.gz"

    """
    samtools collate \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reference} \\
        -O \\
        ${input} \\
        . |

    samtools fastq \\
        ${args2} \\
        --threads ${task.cpus} \\
        ${reference} \\
        -0 ${prefix}_other.fq.gz \\
        ${output}
    """

    stub:
    def prefix = output_prefix ?: id
    def empty = "echo | bgzip -c "
    def interleave_command = interleave && !single_end ? "${empty}> ${prefix}_interleaved.fq.gz" : ""
    def other_command = "${empty} > ${prefix}_other.fq.gz"
    def output1_command = !interleave ? "${empty}> ${prefix}_1.fq.gz" : ""
    def output2_command = !interleave && !single_end ? "${empty}> ${prefix}_2.fq.gz" : ""
    def singleton_command = "${empty}> ${prefix}_singleton.fq.gz"

    """
    ${interleave_command}
    ${other_command}
    ${output1_command}
    ${output2_command}
    ${singleton_command}
    """
}
