// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSBITS_UPDHUNTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        bed: Path?,
        ngsbits_updhunter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        igv: file("*.igv"),
    )

    script:
    def args = ngsbits_updhunter_args ?: ''
    def prefix = output_prefix ?: id
    def out_informative = args.contains('-out_informative') ? '' : "-out_informative ${prefix}.igv"
    def exclude = bed ? "-exclude ${bed}" : ''

    """
    UpdHunter \\
        -in ${vcf} \\
        ${exclude} \\
        ${out_informative} \\
        ${args} \\
        -out ${prefix}.tsv


    """

    stub:
    def args = ngsbits_updhunter_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.tsv
    touch ${prefix}.igv

    """
}
