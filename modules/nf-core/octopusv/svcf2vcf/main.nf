// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_SVCF2VCF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcf: Path,
        octopusv_svcf2vcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = octopusv_svcf2vcf_args ?: ''
    def prefix = output_prefix ?: id
    """
    octopusv svcf2vcf \\
        -i ${svcf} \\
        -o ${prefix}.vcf \\
        ${args}
    """

    stub:
    def args = octopusv_svcf2vcf_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.vcf
    """
}
