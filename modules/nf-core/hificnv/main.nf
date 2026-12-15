// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIFICNV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        maf: Path?,
        ref: Path,
        exclude: Path?,
        expected_cn: Path?,
        hificnv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        copynum: file("*.copynum.bedgraph"),
        depth: file("*.depth.bw"),
        maf: file("*.maf.bw", optional: true),
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = hificnv_args ?: ''
    def prefix = output_prefix ?: id

    // handle optional inputs
    def maf_arg = maf ? "--maf ${maf}" : ""
    def exclude_arg = exclude ? "--exclude ${exclude}" : ""
    def expected_cn_arg = expected_cn ? "--expected-cn ${expected_cn}" : ""

    """
    hificnv \\
        --bam ${bam} \\
        --ref ${ref} \\
        ${maf_arg} \\
        ${exclude_arg} \\
        ${expected_cn_arg} \\
        --threads ${task.cpus} \\
        --output-prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def create_maf = maf ? "touch ${prefix}.maf.bw" : ""

    """
    touch ${prefix}.depth.bw
    touch ${prefix}.copynum.bedgraph
    ${create_maf}
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
