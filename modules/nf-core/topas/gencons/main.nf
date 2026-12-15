// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TOPAS_GENCONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_indels: Path?,
        reference: Path,
        fai: Path?,
        vcf_output: Boolean,
        topas_gencons_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta.gz"),
        vcf: file("*.vcf.gz", optional: true),
        ccf: file("*.ccf"),
        log: file("*.log"),
    )

    script:
    def args = topas_gencons_args ?: ''
    def prefix = output_prefix ?: id
    def vcfoutput = vcf_output ? "-vcf_out ${prefix}.vcf" : ""
    def optionalfai = fai ? "-fai ${fai}" : ""
    def optionalvcfindels = vcf_indels ? "-indels ${vcf_indels}" : ""

    if ("${reference}" == "${prefix}.fasta" || "${reference}" == "${prefix}.fasta.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """

    topas \\
        GenConS \\
        ${args} \\
        -o ${prefix}.fasta \\
        -snps ${vcf} \\
        ${optionalvcfindels} \\
        ${optionalfai} \\
        ${vcfoutput} \\
        -ref ${reference}

    gzip -n ${prefix}.fasta

    if [[ -f ${prefix}.vcf ]];then
        gzip -n ${prefix}.vcf
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    def vcfoutput = vcf_output ? "echo \"\" | gzip > ${prefix}.vcf.gz" : ""

    if ("${reference}" == "${prefix}.fasta" || "${reference}" == "${prefix}.fasta.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.fasta.gz
    touch ${prefix}.fastq.ccf
    touch ${prefix}.fastq.log
    ${vcfoutput}
    """
}
