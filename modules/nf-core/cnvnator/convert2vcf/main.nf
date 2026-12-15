// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVNATOR_CONVERT2VCF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        calls: Path,
        cnvnator_convert2vcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = cnvnator_convert2vcf_args ?: ''
    def prefix = output_prefix ?: id
    """
    cnvnator2VCF.pl \\
        ${calls} \\
        ${args} \\
        > ${prefix}.vcf
    """

    stub:
    def args = cnvnator_convert2vcf_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.vcf
    """
}
