// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_ADDMOSTSEVERECONSEQUENCE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        variant_consequences: Path,
        custom_addmostsevereconsequence_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = custom_addmostsevereconsequence_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    add_most_severe_consequence.py \\
        ${args} \\
        --file_in ${vcf} \\
        --file_out ${prefix}.vcf \\
        --variant_csq ${variant_consequences}

    bgzip \\
        ${args2} \\
        --threads ${task.cpus} \\
        ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
