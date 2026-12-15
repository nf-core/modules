// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_CLEAN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        fasta: Path?,
        octopusv_clean_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = octopusv_clean_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_arg = fasta ? "-g ${fasta}" : ""
    """
    vcf_in="${vcf}"
    if [[ "${vcf}" == *.gz ]]; then
        gunzip -c ${vcf} > ${prefix}.input.vcf
        vcf_in="${prefix}.input.vcf"
    fi

    octopusv clean \\
        \${vcf_in} \\
        ${prefix}.vcf.gz \\
        ${fasta_arg} \\
        ${args}
    """

    stub:
    def args = octopusv_clean_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    echo "" | gzip > ${prefix}.vcf.gz
    """
}
