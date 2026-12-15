// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESEQ_CCURVE {
    tag id
    label 'process_single'
    label 'error_ignore'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        preseq_ccurve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        c_curve: file("*.c_curve.txt"),
        log: file("*.log"),
    )

    script:
    def args = preseq_ccurve_args ?: ''
    def prefix = output_prefix ?: id
    def paired_end = single_end ? '' : '-pe'
    """
    preseq \\
        c_curve \\
        ${args} \\
        ${paired_end} \\
        -output ${prefix}.c_curve.txt \\
        ${bam}
    cp .command.err ${prefix}.command.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.c_curve.txt
    touch ${prefix}.command.log
    """
}
