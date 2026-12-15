// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VT_DECOMPOSEBLOCKSUB {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        index: Path?,
        intervals: Path?,
        vt_decomposeblocksub_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = vt_decomposeblocksub_args ?: ''
    def prefix = output_prefix ?: "${id}_decomposeblocksub"

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def bed = intervals ? "-i ${intervals}" : ""
    """
    vt decompose_blocksub \\
        -o ${prefix}.vcf.gz \\
        ${bed} \\
        ${args} \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: "${id}_decomposeblocksub"

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
