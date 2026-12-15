// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEBREAK {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path?,
        debreak_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = debreak_args ?: ''
    def ref_arg = fasta ? "-r ${fasta}" : ""
    """
    debreak \\
        --bam ${bam} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${ref_arg} \\
        ${args}

    mv ${prefix}/debreak.vcf ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    """
}
