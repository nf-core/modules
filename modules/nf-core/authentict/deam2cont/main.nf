// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTHENTICT_DEAM2CONT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        config: Path?,
        positions: Path?,
        samtools_view_args: String?,
        authentict_deam2cont_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = samtools_view_args ?: ''
    def args2 = authentict_deam2cont_args ?: ''
    def prefix = output_prefix ?: id
    def config_file = config ? "-c ${config}" : ""
    def positions_file = positions ? "-p ${positions}" : ""

    """
    samtools view ${args} ${bam} | AuthentiCT \\
        deam2cont \\
        ${args2} \\
        ${config_file} \\
        ${positions_file} \\
        - \\
        > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
