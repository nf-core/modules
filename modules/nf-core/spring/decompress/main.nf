// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPRING_DECOMPRESS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        spring: Path,
        write_one_fastq_gz: Boolean,
        spring_decompress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fastq.gz"),
    )

    script:
    def args = spring_decompress_args ?: ''
    def prefix = output_prefix ?: id
    def output = write_one_fastq_gz ? "-o ${prefix}.fastq.gz" : "-o ${prefix}_R1.fastq.gz ${prefix}_R2.fastq.gz"
    """
    spring \\
        -d \\
        -g \\
        -t ${task.cpus} \\
        ${args} \\
        -i ${spring} \\
        ${output}
    """

    stub:
    def prefix = output_prefix ?: id
    def output = write_one_fastq_gz ? "echo '' | gzip > ${prefix}.fastq.gz" : "echo '' | gzip > ${prefix}_R1.fastq.gz; echo '' | gzip > ${prefix}_R2.fastq.gz"
    """
    ${output}
    """
}
