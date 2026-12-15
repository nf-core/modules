// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VEMBRANE_FILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        expression: String,
        vembrane_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,bcf,bcf.gz}"),
    )

    script:
    def args = vembrane_filter_args ?: ''
    def prefix = output_prefix ?: id
    extension = args.contains("--output-fmt vcf") || args.contains("-Ovcf")
        ? "vcf"
        : args.contains("--output-fmt bcf") || args.contains("-Obcf")
            ? "bcf"
            : args.contains("--output-fmt uncompressed-bcf") || args.contains("-Ouncompressed-bcf")
                ? "bcf.gz"
                : "vcf"
    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    vembrane filter \\
        ${args} \\
        ${expression} \\
        -o ${prefix}.${extension} \\
        ${vcf}
    """

    stub:
    def args = vembrane_filter_args ?: ''
    def prefix = output_prefix ?: id
    extension = args.contains("--output-fmt vcf") || args.contains("-Ovcf")
        ? "vcf"
        : args.contains("--output-fmt bcf") || args.contains("-Obcf")
            ? "bcf"
            : args.contains("--output-fmt uncompressed-bcf") || args.contains("-Ouncompressed-bcf")
                ? "bcf.gz"
                : "vcf"
    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${extension}
    """
}
