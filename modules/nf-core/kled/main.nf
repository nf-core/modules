// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KLED {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        kled_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    kled \
        ${kled_args ?: ''} \\
        --Ref=${fasta} \\
        --threads=${task.cpus} \\
        ${bam} \\
        > ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    """
}
