// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPSIFT_DBNSFP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path?,
        database: Path,
        dbs_tbi: Path,
        snpsift_dbnsfp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = snpsift_dbnsfp_args ?: ''
    def prefix = output_prefix ?: id
    """
    SnpSift \\
        dbnsfp \\
        ${args} \\
        -db ${database} \\
        ${vcf} > ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    """
}
