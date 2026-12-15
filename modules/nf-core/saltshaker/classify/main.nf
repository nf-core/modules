// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SALTSHAKER_CLASSIFY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        call: Path,
        mito_name: String,
        saltshaker_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        classify: file("*_classify_metadata.tsv"),
        txt: file("*_classify.txt"),
        vcf: file("*saltshaker.vcf", optional: true),
    )

    script:
    def args = saltshaker_classify_args ?: ''
    def prefix = output_prefix ?: id

    """
    saltshaker classify \\
        --prefix ${prefix} \\
        --input-dir . \\
        --chr-format ${mito_name} \\
        ${args}

    """

    stub:
    def args = saltshaker_classify_args ?: ''
    def prefix = output_prefix ?: id
    def touch_vcf = args.contains('--vcf') ? "touch ${prefix}.saltshaker.vcf" : ''

    """
    echo ${args}

    ${touch_vcf}
    touch ${prefix}.saltshaker_classify.txt
    touch ${prefix}.saltshaker_classify_metadata.tsv
    """
}
