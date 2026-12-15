// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOLODECK_METHYLATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fai: Path,
        vcf: Path?,
        holodeck_methylate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = holodeck_methylate_args ?: ''
    def prefix = output_prefix ?: id
    def vcf_arg = vcf ? "--vcf ${vcf}" : ""
    """
    holodeck \\
        methylate \\
        --reference ${fasta} \\
        ${vcf_arg} \\
        --output ${prefix}.vcf.gz \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
