// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_FASTQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fgumi_fastq_args: String?,
        gzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
    )

    script:
    def args = fgumi_fastq_args ?: ''
    def args2 = gzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    fgumi \\
        fastq \\
        --input ${bam} \\
        --threads ${task.cpus} \\
        ${args} \\
        | gzip -c ${args2} > ${prefix}.fastq.gz
    """

    stub:
    def args = fgumi_fastq_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
