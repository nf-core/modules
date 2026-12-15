// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_CALL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        intervals: Path?,
        fasta: Path,
        lofreq_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = lofreq_call_args ?: ''
    def prefix = output_prefix ?: id
    def options_intervals = intervals ? "-l ${intervals}" : ""
    """
    lofreq \\
        call \\
        ${args} \\
        ${options_intervals} \\
        -f ${fasta} \\
        -o ${prefix}.vcf.gz \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
