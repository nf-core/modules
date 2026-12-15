// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DUPHOLD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment_file: Path,
        alignment_index: Path,
        sv_variants: Path,
        snp_variants: Path?,
        snp_variants_index: Path?,
        fasta: Path,
        fasta_fai: Path,
        duphold_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = duphold_args ?: ''
    def prefix = output_prefix ?: id

    def snp_annotation = snp_variants ? "--snp ${snp_variants}" : ""

    """
    duphold \\
        ${args} \\
        --threads ${task.cpus} \\
        --output ${prefix}.vcf.gz \\
        --vcf ${sv_variants} \\
        --bam ${alignment_file} \\
        --fasta ${fasta} \\
        ${snp_annotation}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
