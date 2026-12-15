// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRANGER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        variant_catalog: Path?,
        stranger_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = stranger_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    def prefix = output_prefix ?: "${id}_stranger"
    def options_variant_catalog = variant_catalog ? "--repeats-file ${variant_catalog}" : ""

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    stranger \\
        ${args} \\
        ${vcf} \\
        ${options_variant_catalog} | bgzip ${args2} -c --threads ${task.cpus} > ${prefix}.vcf.gz

    tabix \\
        ${args3} \\
        --threads ${task.cpus} \\
        ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}_stranger"

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
