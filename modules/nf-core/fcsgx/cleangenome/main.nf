// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FCSGX_CLEANGENOME {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fcsgx_report: Path,
        fcsgx_cleangenome_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cleaned: file("*.cleaned.fasta"),
        contaminants: file("*.contaminants.fasta"),
    )

    script:
    def args = fcsgx_cleangenome_args ?: ''
    def prefix = output_prefix ?: id
    """
    gx \\
        clean-genome \\
        --input ${fasta} \\
        --action-report ${fcsgx_report} \\
        --output ${prefix}.cleaned.fasta \\
        --contam-fasta-out ${prefix}.contaminants.fasta \\
        ${args}
    """

    stub:
    // def args = fcsgx_cleangenome_args ?: ''
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cleaned.fasta
    touch ${prefix}.contaminants.fasta
    """
}
