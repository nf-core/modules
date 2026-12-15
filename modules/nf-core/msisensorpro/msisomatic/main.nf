// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MSISENSORPRO_MSISOMATIC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        normal: Path,
        normal_index: Path,
        tumor: Path,
        tumor_index: Path,
        intervals: Path?,
        fasta: Path?,
        msisensor_scan: Path,
        msisensorpro_msisomatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output_report: file(prefix),
        output_dis: file("${prefix}_dis"),
        output_all: file("${prefix}_all"),
        output_unstable: file("${prefix}_unstable"),
    )

    script:
    def args = msisensorpro_msisomatic_args ?: ''
    prefix = output_prefix ?: id
    def fasta_cmd = fasta ? "-g ${fasta}" : ""
    def intervals_cmd = intervals ? " -e ${intervals} " : ""

    """
    msisensor-pro \\
        msi \\
        -d ${msisensor_scan} \\
        -n ${normal} \\
        -t ${tumor} \\
        ${fasta_cmd} \\
        -o ${prefix} \\
        -b ${task.cpus} \\
        ${intervals_cmd} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}
    touch ${prefix}_dis
    touch ${prefix}_all
    touch ${prefix}_unstable
    """
}
