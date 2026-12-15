// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process POPSCLE_DSCPILEUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        vcf: Path,
        popscle_dscpileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cel: file('*.cel.gz'),
        plp: file('*.plp.gz'),
        var: file('*.var.gz'),
        umi: file('*.umi.gz'),
    )

    script:
    def args = popscle_dscpileup_args ?: ''
    def prefix = output_prefix ?: id

    """
    popscle dsc-pileup \\
        --sam ${bam} \\
        --vcf ${vcf} \\
        --out ${prefix} \\
        ${args} \\
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.cel.gz
    echo "" | gzip > ${prefix}.var.gz
    echo "" | gzip > ${prefix}.plp.gz
    echo "" | gzip > ${prefix}.umi.gz
    """
}
