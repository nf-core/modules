// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HTSNIMTOOLS_VCFCHECK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        background_vcf: Path,
        background_tbi: Path,
        htsnimtools_vcfcheck_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = htsnimtools_vcfcheck_args ?: ''
    def prefix = output_prefix ?: id
    """
    hts_nim_tools \\
        vcf-check \\
        ${args} \\
        ${background_vcf} \\
        ${vcf} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
