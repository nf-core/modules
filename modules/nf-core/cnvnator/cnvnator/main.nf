// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVNATOR_CNVNATOR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path?,
        bai: Path?,
        root: Path?,
        fasta: Path?,
        fai: Path?,
        step: String,
        cnvnator_cnvnator_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs root, 'input/'

    output:
    record(
        id: id,
        root: file("${prefix}.root", optional: true),
        tab: file("${prefix}.tab", optional: true),
    )

    script:
    def args = cnvnator_cnvnator_args ?: ''
    def input_cmd = bam ? "-tree ${bam}" : ''
    prefix = output_prefix ?: id
    def reference = ''
    if (fasta) {
        reference = fasta.isDirectory() ? "-d ${fasta}" : "-fasta ${fasta}"
    }
    def calls_cmd = args.contains("-call") ? "> ${prefix}.tab" : ''
    def cp_cmd = root ? "cp input/* ${prefix}.root" : ""
    """
    ${cp_cmd}
    cnvnator \\
        -root ${prefix}.root \\
        ${args} \\
        ${reference} \\
        ${input_cmd} \\
        ${calls_cmd}
    """

    stub:
    def args = cnvnator_cnvnator_args ?: ''
    prefix = output_prefix ?: id
    def touch_cmd = args.contains("-call") ? "touch ${prefix}.tab" : "touch ${prefix}.root"
    """
    ${touch_cmd}
    """
}
