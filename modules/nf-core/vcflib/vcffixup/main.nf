// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCFLIB_VCFFIXUP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        vcflib_vcffixup_args: String?,
        bcftools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,bcf}{,.gz}"),
        index: file("*.{csi,tbi}", optional: true),
    )

    script:
    def args = vcflib_vcffixup_args ?: ''
    def args2 = bcftools_args ?: ''
    def prefix = output_prefix ?: "${id}.fixed"

    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf"

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    vcffixup \\
        ${args} \\
        ${vcf} \\
        | bcftools view ${args2} -o ${prefix}.${extension}
    """

    stub:
    def prefix = output_prefix ?: "${id}.fixed"
    def args2 = bcftools_args ?: ''
    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def stub_index = args2.contains("--write-index=tbi") || args2.contains("-W=tbi")
        ? "tbi"
        : args2.contains("--write-index=csi") || args2.contains("-W=csi")
            ? "csi"
            : args2.contains("--write-index") || args2.contains("-W")
                ? "csi"
                : ""

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && stub_index ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${stub_index}" : ""

    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}
