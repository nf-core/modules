// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WGSIM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        wgsim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fastq"),
    )

    script:
    def args = wgsim_args ?: ''
    def prefix = output_prefix ?: id
    """
    wgsim \\
        ${args} \\
        ${fasta} \\
        ${prefix}_R1.fastq \\
        ${prefix}_R2.fastq
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_R1.fastq
    touch ${prefix}_R2.fastq
    """
}
