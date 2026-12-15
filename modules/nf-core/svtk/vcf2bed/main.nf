// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVTK_VCF2BED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        svtk_vcf2bed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = svtk_vcf2bed_args ?: ''
    def prefix = output_prefix ?: id

    """
    svtk vcf2bed \\
        ${vcf} \\
        ${prefix}.bed \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bed
    """
}
