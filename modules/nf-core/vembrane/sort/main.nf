// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VEMBRANE_SORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        expression: String,
        vembrane_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,bcf,bcf.gz}"),
    )

    script:
    def args = vembrane_sort_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains('--output-fmt bcf')
        ? 'bcf'
        : args.contains('--output-fmt bcf.gz') ? 'bcf.gz' : 'vcf'
    """
    vembrane sort \\
        ${args} \\
        --output ${prefix}.${suffix} \\
        '${expression}' \\
        ${vcf}
    """

    stub:
    def args = vembrane_sort_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains('--output-fmt bcf')
        ? 'bcf'
        : args.contains('--output-fmt bcf.gz') ? 'bcf.gz' : 'vcf'
    """
    touch ${prefix}.${suffix}
    """
}
