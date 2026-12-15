// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEARNMSA_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        learnmsa_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.aln"),
    )

    script:
    def args = learnmsa_align_args ?: ''
    def prefix = output_prefix ?: id

    """
    learnMSA \\
        -i ${fasta} \\
        -o "${prefix}.aln" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.aln
    """
}
