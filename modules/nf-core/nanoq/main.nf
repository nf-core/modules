// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    //One of the following: fastq, fastq.gz, fastq.bz2, fastq.lzma, fasta, fasta.gz, fasta.bz2, fasta.lzma.
    record(
        id: String,
        ontreads: Path,
        output_format: String,
        nanoq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.{stats,json}"),
        reads: file("${prefix}.${output_format}"),
    )

    script:
    def args = nanoq_args ?: ''
    prefix = output_prefix ?: "${id}_filtered"
    """
    nanoq -i ${ontreads} \\
        ${args} \\
        -r ${prefix}.stats \\
        -o ${prefix}.${output_format}
    """

    stub:
    prefix = output_prefix ?: "${id}_filtered"
    """
    echo "" | gzip > ${prefix}.${output_format}
    touch ${prefix}.stats
    """
}
