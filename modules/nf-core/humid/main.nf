// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HUMID {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        umi_file: Path?,
        humid_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("${prefix}.log"),
        dedup: files("*_dedup*.fastq.gz", optional: true),
        annotated: files("*_annotated*.fastq.gz", optional: true),
        stats: file(prefix, type: 'dir', optional: true),
    )

    script:
    def args = humid_args ?: ''
    prefix = output_prefix ?: id
    def umis = umi_file?.name ?: ''

    """
    humid \\
        ${args} \\
        -d ${prefix} \\
        -l ${prefix}.log \\
        ${reads.join(' ')} \\
        ${umis} \\

    mv ${prefix}/*.fastq* .
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    echo "" | gzip > ${prefix}_1_dedup.fastq.gz
    echo "" | gzip > ${prefix}_2_dedup.fastq.gz
    echo "" | gzip > ${prefix}_1_annotated.fastq.gz
    echo "" | gzip > ${prefix}_2_annotated.fastq.gz
    touch ${prefix}/stats.dat
    touch ${prefix}/neigh.dat
    touch ${prefix}/counts.dat
    touch ${prefix}/clusters.dat
    touch ${prefix}.log
    """
}
