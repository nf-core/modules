// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WISECONDORX_CONVERT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path?,
        fasta_fai: Path?,
        wisecondorx_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        npz: file("*.npz"),
    )

    script:
    def args = wisecondorx_convert_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""

    """
    WisecondorX convert \\
        ${bam} \\
        ${prefix} \\
        ${reference} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.npz
    """
}
