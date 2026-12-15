// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCFLIB_VCFFILTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        vcflib_vcffilter_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = vcflib_vcffilter_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: "${id}.filter"

    if (!(args.contains("-f") || args.contains("--info-filter") || args.contains("-g") || args.contains("--genotype-filter"))) {
        error("VCFLIB_VCFFILTER requires either the -f/--info-filter or -g/--genotype-filter arguments to be supplied using vcflib_vcffilter_args.")
    }
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    vcffilter \\
        ${args} \\
        ${vcf} \\
        | bgzip -c ${args2} > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}.filter"

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo | gzip > ${prefix}.vcf.gz
    """
}
