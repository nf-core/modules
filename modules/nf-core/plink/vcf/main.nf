// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_VCF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        plink_vcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed", optional: true),
        bim: file("*.bim", optional: true),
        fam: file("*.fam", optional: true),
    )

    script:
    def args = plink_vcf_args ?: ''
    def prefix = output_prefix ?: id

    """
    plink \\
        --vcf ${vcf} \\
        ${args} \\
        --threads ${task.cpus} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bed
    touch ${prefix}.bim
    touch ${prefix}.fam
    """
}
