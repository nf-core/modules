// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TOBIAS_ATACORRECT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        peaks: Path,
        fasta: Path,
        tobias_atacorrect_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        corrected: file("*_corrected.bw"),
        expected: file("*_expected.bw"),
        uncorrected: file("*_uncorrected.bw", optional: true),
        bias: file("*_bias.bw", optional: true),
        report: file("*_atacorrect.pdf", optional: true),
    )

    script:
    def args = tobias_atacorrect_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkdir -p .matplotlib
    export MPLCONFIGDIR="\${PWD}/.matplotlib"

    TOBIAS ATACorrect \\
        --bam ${bam} \\
        --genome ${fasta} \\
        --peaks ${peaks} \\
        --prefix ${prefix} \\
        --outdir . \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_corrected.bw
    touch ${prefix}_expected.bw
    touch ${prefix}_uncorrected.bw
    touch ${prefix}_bias.bw
    touch ${prefix}_atacorrect.pdf
    """
}
