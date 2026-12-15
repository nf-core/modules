// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVTYPER_SVTYPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bam_index: Path,
        vcf: Path?,
        fasta: Path,
        fai: Path,
        svtyper_svtyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        gt_vcf: file("*.vcf"),
        bam: file("*.bam"),
    )

    script:
    def args = svtyper_svtyper_args ?: ''
    def prefix = output_prefix ?: id
    def vcf_opt = vcf ? "--input_vcf ${vcf}" : ""
    if ("${vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    svtyper \\
        ${vcf_opt} \\
        --bam ${bam} \\
        --lib_info ${prefix}.json \\
        --output_vcf ${prefix}.vcf \\
        --ref_fasta ${fasta} \\
        --write_alignment ${prefix}.bam \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    touch ${prefix}.vcf
    touch ${prefix}.bam
    """
}
