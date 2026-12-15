// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_BSCONV {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        index: Path,
        biscuit_bsconv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = biscuit_bsconv_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit bsconv \\
        ${args} \\
        ${index}/${fasta} \\
        ${bam} \\
        ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
