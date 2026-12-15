// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESEQ_LCEXTRAP {
    tag id
    label 'process_single'
    label 'error_retry'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        preseq_lcextrap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        lc_extrap: file("*.lc_extrap.txt"),
        log: file("*.log"),
    )

    script:
    def args = preseq_lcextrap_args ?: ''
    // Upstream's `args.join(' -defects')` is String.join, which returns an empty string
    args = task.attempt > 1 ? '' : args
    def prefix = output_prefix ?: id
    def paired_end = single_end ? '' : '-pe'
    """
    preseq \\
        lc_extrap \\
        ${args} \\
        ${paired_end} \\
        -output ${prefix}.lc_extrap.txt \\
        ${bam}
    cp .command.err ${prefix}.command.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.lc_extrap.txt
    touch ${prefix}.command.log
    """
}
