// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_READDISTRIBUTION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_readdistribution_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.read_distribution.txt"),
    )

    script:
    def args = rseqc_readdistribution_args ?: ''
    def prefix = output_prefix ?: id
    """
    read_distribution.py \\
        ${args} \\
        -i ${bam} \\
        -r ${bed} \\
        > ${prefix}.read_distribution.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.read_distribution.txt
    """
}
