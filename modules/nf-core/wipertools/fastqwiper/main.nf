// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WIPERTOOLS_FASTQWIPER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        wipertools_fastqwiper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wiped_fastq: file("${prefix}.fastq.gz"),
        report: file("*.report"),
    )

    script:
    def args = wipertools_fastqwiper_args ?: ''
    prefix = output_prefix ?: "${id}_wiped"
    if ("${fastq}" == "${prefix}.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    wipertools \\
        fastqwiper \\
        -i ${fastq} \\
        -o ${prefix}.fastq.gz \\
        -r ${prefix}.report \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_wiped"
    if ("${fastq}" == "${prefix}.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.fastq.gz
    touch ${prefix}.report
    """
}
