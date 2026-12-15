// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CMSEQ_POLYMUT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path?,
        gff: Path,
        fasta: Path?,
        cmseq_polymut_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        polymut: file("*.txt"),
    )

    script:
    def args = cmseq_polymut_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_refid = fasta ? "-c ${fasta}" : ""
    def sortindex = bai ? "" : "--sortindex"
    """
    polymut.py \\
        ${args} \\
        ${sortindex} \\
        ${fasta_refid} \\
        --gff_file ${gff} \\
        ${bam} > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
