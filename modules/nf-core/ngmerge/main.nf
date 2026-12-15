// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGMERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        ngmerge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_reads: file("*.merged.fq.gz"),
        unstitched_read1: file("*_1.fastq.gz"),
        unstitched_read2: file("*_2.fastq.gz"),
    )

    script:
    def args = ngmerge_args ?: ''
    def prefix = output_prefix ?: id

    """
    NGmerge \\
        -1 ${reads[0]} \\
        -2 ${reads[1]} \\
        -o ${prefix}.merged.fq.gz \\
        -f ${prefix}_unstitched \\
        -z \\
        -n ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.merged.fq.gz
    echo "" | gzip > ${prefix}_unstitched_1.fastq.gz
    echo "" | gzip > ${prefix}_unstitched_2.fastq.gz
    """
}
