// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_SVDECOMPOSE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        tbi: Path?,
        rtgtools_svdecompose_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        index: files("*.vcf.gz.tbi"),
    )

    script:
    def args = rtgtools_svdecompose_args ?: ""
    def prefix = output_prefix ?: id
    def index_vcf = tbi ? "" : "rtg index ${input}"
    def avail_mem = "${task.memory.toGiga()}G"
    if ("${input}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    ${index_vcf}

    rtg RTG_MEM=${avail_mem} svdecompose \\
        ${args} \\
        --input=${input} \\
        --output=${prefix}.vcf.gz

    rtg index ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${input}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo | gzip -n > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
