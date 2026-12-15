// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FLASH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        flash_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged: file("${prefix}.extendedFrags.fastq.gz"),
        notcombined: files("${prefix}.notCombined_*.fastq.gz"),
        histogram: file("${prefix}.hist"),
    )

    script:
    def args = flash_args ?: ''
    prefix = output_prefix ?: id
    if (reads.join(' ') == "${prefix}.extendedFrags.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (reads.join(' ') == "${prefix}.notCombined_1.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (reads.join(' ') == "${prefix}.notCombined_2.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    flash \\
        ${args} \\
        -o ${prefix} \\
        -z \\
        ${reads[0]} \\
        ${reads[1]}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.extendedFrags.fastq.gz
    echo "" | gzip > ${prefix}.notCombined_1.fastq.gz
    echo "" | gzip > ${prefix}.notCombined_2.fastq.gz
    touch ${prefix}.hist
    """
}
