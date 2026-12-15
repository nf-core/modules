// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRTOOLS_MERGESTR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        tbis: List<Path>,
        trtools_mergestr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = trtools_mergestr_args ?: ''
    def prefix = output_prefix ?: "${id}_mergestr"
    if (vcfs.any { vcf -> "${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz" }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def input = vcfs.join(",")

    """
    mergeSTR \\
        --vcfs ${input} \\
        --out ${prefix} \\
        ${args}

    bgzip -f ${prefix}.vcf
    tabix -f -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}_mergestr"

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
