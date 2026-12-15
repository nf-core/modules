// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCFEXPRESS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        prelude: Path?,
        extension: String?,
        vcfexpress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
    )

    script:
    def args = vcfexpress_args ?: ''
    def prefix = output_prefix ?: "${id}_express"
    def suffix = extension ?: 'vcf.gz'
    def lua_prelude = prelude ? "--lua-prelude ${prelude}" : ''

    """
    vcfexpress filter \
    ${args} \
    ${lua_prelude} \
    ${vcf} \
    --output ${prefix}.${suffix}
    """

    stub:
    def args = vcfexpress_args ?: ''
    def prefix = output_prefix ?: "${id}_express"
    def suffix = extension ?: 'vcf.gz'

    """
    echo ${args}

    echo "" | gzip > ${prefix}.${suffix}
    """
}
