// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SURVIVOR_FILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf_file: Path,
        bed: Path?,
        minsv: Integer,
        maxsv: Integer,
        minallelefreq: Float,
        minnumreads: Integer,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    def bed_file = bed ? "${bed}" : "NA"

    if ("${vcf_file}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    SURVIVOR \\
        filter \\
        ${vcf_file} \\
        ${bed_file} \\
        ${minsv} \\
        ${maxsv} \\
        ${minallelefreq} \\
        ${minnumreads} \\
        ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${vcf_file}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.vcf
    """
}
