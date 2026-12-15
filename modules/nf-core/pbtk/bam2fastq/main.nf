// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBTK_BAM2FASTQ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        pbi: Path,
        pbtk_bam2fastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.${extension}"),
    )

    script:
    def args = pbtk_bam2fastq_args ?: ''
    def prefix = output_prefix ?: id
    extension = args.contains('-u') ? 'fastq' : 'fastq.gz'
    """
    bam2fastq \\
        ${args} \\
        -j ${task.cpus} \\
        -o ${prefix} \\
        ${bam}
    """

    stub:
    def args = pbtk_bam2fastq_args ?: ''
    def prefix = output_prefix ?: id
    def gzip = args.contains('-u') ? '' : "gzip *.fastq"
    extension = args.contains('-u') ? 'fastq' : 'fastq.gz'
    """
    touch ${prefix}.fastq
    ${gzip}
    """
}
