// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_DICT {
    tag "${fasta}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        samtools_dict_args: String?
    )

    output:
    record(
        id: id,
        dict: file("*.dict"),
    )

    script:
    def args = samtools_dict_args ?: ''
    """
    samtools \\
        dict \\
        ${args} \\
        ${fasta} \\
        > ${fasta}.dict

    """

    stub:
    """
    touch ${fasta}.dict
    """
}
