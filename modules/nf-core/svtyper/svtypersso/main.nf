// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVTYPER_SVTYPERSSO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bam_index: Path,
        vcf: Path?,
        fasta: Path?,
        svtyper_svtypersso_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gt_vcf: file("*.vcf"),
        json: file("*.json"),
    )

    script:
    def args = svtyper_svtypersso_args ?: ''
    def prefix = output_prefix ?: id
    def vcf_opt = vcf ? "--input_vcf ${vcf}" : ""
    def fasta_opt = fasta ? "--ref_fasta ${fasta}" : ""
    if ("${vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    svtyper-sso \\
        --bam ${bam} \\
        ${vcf_opt} \\
        ${fasta_opt} \\
        --output_vcf ${prefix}.vcf \\
        --lib_info ${prefix}.json \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    touch ${prefix}.vcf
    """
}
