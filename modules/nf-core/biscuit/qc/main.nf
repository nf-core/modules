// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_QC {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        fasta: Path,
        index: Path,
        biscuit_qc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reports: files("*.txt"),
    )

    script:
    def args = biscuit_qc_args ?: ''
    def prefix = output_prefix ?: id
    def se = single_end ? "-s" : ""
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit qc \\
        ${args} \\
        ${se} \\
        ${index}/${fasta} \\
        ${bam} \\
        ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_CpGRetentionByReadPos.txt
    touch ${prefix}_CpHRetentionByReadPos.txt
    touch ${prefix}_dup_report.txt
    touch ${prefix}_isize_table.txt
    touch ${prefix}_mapq_table.txt
    touch ${prefix}_strand_table.txt
    touch ${prefix}_totalReadConversionRate.txt
    """
}
