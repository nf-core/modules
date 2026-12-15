// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_FILTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        lofreq_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.gz"),
    )

    script:
    def args = lofreq_filter_args ?: ''
    def prefix = output_prefix ?: id
    """
    lofreq \\
        filter \\
        ${args} \\
        -i ${vcf} \\
        -o ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
