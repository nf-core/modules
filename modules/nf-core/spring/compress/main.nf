// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPRING_COMPRESS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq1: Path,
        fastq2: Path?,
        spring_compress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        spring: file("*.spring"),
    )

    script:
    def args = spring_compress_args ?: ''
    def prefix = output_prefix ?: id
    def input = single_end ? "-i ${fastq1}" : "-i ${fastq1} ${fastq2}"
    """
    spring \\
        -c \\
        -g \\
        -t ${task.cpus} \\
        ${args} \\
        ${input} \\
        -o ${prefix}.spring
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" > ${prefix}.spring
    """
}
