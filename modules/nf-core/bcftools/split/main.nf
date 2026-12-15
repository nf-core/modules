// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_SPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split_vcf: files("*.vcf.gz"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    bcftools index -s ${vcf} |\\
    cut -f 1 | \\
    while read C; do \\
        bcftools view -O z -o ${prefix}.\${C}.vcf.gz ${vcf} --regions "\${C}" ;\\
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.chr1.vcf.gz"
    touch "${prefix}.chr2.vcf.gz"
    """
}
