// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GVCFTOOLS_EXTRACTVARIANTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gvcf: Path,
        gvcftools_extractvariants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = gvcftools_extractvariants_args ?: ''
    def prefix = output_prefix ?: id
    def open_gvcf = gvcf.extension == "gz" ? "gzip -dc ${gvcf}" : "cat ${gvcf}"

    """
    ${open_gvcf} |
    extract_variants \\
        ${args} \\
        ${gvcf} |
    gzip -c > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
