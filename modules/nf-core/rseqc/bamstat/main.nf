// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_BAMSTAT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        rseqc_bamstat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.bam_stat.txt"),
    )

    script:
    def args = rseqc_bamstat_args ?: ''
    def prefix = output_prefix ?: id
    """
    bam_stat.py \\
        -i ${bam} \\
        ${args} \\
        > ${prefix}.bam_stat.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam_stat.txt
    """
}
