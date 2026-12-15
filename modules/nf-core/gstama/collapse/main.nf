// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GSTAMA_COLLAPSE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        gstama_collapse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*_collapsed.bed"),
        bed_trans_reads: file("*_trans_read.bed"),
        local_density_error: file("*_local_density_error.txt"),
        polya: file("*_polya.txt"),
        read: file("*_read.txt"),
        strand_check: file("*_strand_check.txt"),
        trans_report: file("*_trans_report.txt"),
        varcov: file("*_varcov.txt", optional: true),
        variants: file("*_variants.txt", optional: true),
    )

    script:
    def args = gstama_collapse_args ?: ''
    def prefix = output_prefix ?: id
    """
    tama_collapse.py \\
        -s ${bam} \\
        -f ${fasta} \\
        -p ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_{collapsed,trans_read}.bed
    touch ${prefix}_{local_density_error,polya,read}.txt
    touch ${prefix}_{strand_check,trans_report,varcov,variants}.txt
    """
}
