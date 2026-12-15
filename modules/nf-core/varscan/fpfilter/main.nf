// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARSCAN_FPFILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        rc: Path,
        varscan_fpfilter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pass_vcf: file("*.pass.vcf.gz"),
        fail_vcf: file("*.fail.vcf.gz"),
    )

    script:
    def args = varscan_fpfilter_args ?: ''
    def prefix = output_prefix ?: id
    def compressed = vcf.name.endsWith('.gz') ? true : false
    """
    ${compressed ? "bgzip -df ${vcf}" : ""}

    varscan fpfilter \\
        ${compressed ? "${vcf.baseName}" : "${vcf}"} \\
        ${rc} \\
        --output-file ${prefix}.pass.vcf \\
        --filtered-file ${prefix}.fail.vcf \\
        ${args}

    bgzip ${prefix}.pass.vcf
    bgzip ${prefix}.fail.vcf
    """

    stub:
    def args = varscan_fpfilter_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.pass.vcf.gz
    echo "" | gzip > ${prefix}.fail.vcf.gz
    """
}
