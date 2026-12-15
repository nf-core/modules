// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VT_DECOMPOSE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        intervals: Path?,
        vt_decompose_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = vt_decompose_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: "${id}_decompose"

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def bed = intervals ? "-i ${intervals}" : ""

    """
    vt decompose \\
        -o ${prefix}.vcf \\
        ${bed} \\
        ${args} \\
        ${vcf}

    bgzip ${args2} --threads ${task.cpus} ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: "${id}_decompose"

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
