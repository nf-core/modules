// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRGT_GENOTYPE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fail_reads_bam: Path?,
        fail_reads_bai: Path?,
        fasta: Path,
        fai: Path,
        repeats: Path,
        karyotype: String?,
        trgt_genotype_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        bam: file("*.spanning.bam", optional: true),
    )

    script:
    def args = trgt_genotype_args ?: ''
    def prefix = output_prefix ?: id
    def karyo = karyotype ? "--karyotype ${karyotype}" : ""
    def fail_reads = fail_reads_bam ? "--fail-reads ${fail_reads_bam}" : ""
    """
    trgt genotype \\
        ${args} \\
        --genome ${fasta} \\
        --reads ${bam} \\
        ${fail_reads} \\
        --repeats ${repeats} \\
        ${karyo} \\
        --threads ${task.cpus} \\
        --output-prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.spanning.bam
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
