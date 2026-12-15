// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VRHYME_LINKBINS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bins: Path,
        vrhyme_linkbins_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        linked_bins: file("*_linked_bins.fasta"),
    )

    script:
    def args = vrhyme_linkbins_args ?: ''
    def prefix = output_prefix ?: id
    """
    link_bin_sequences.py \\
        -i ${bins} \\
        -o vRhyme_linked_bins \\
        -e fasta \\
        ${args}

    cat vRhyme_linked_bins/*.fasta > ${prefix}_linked_bins.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_linked_bins.fasta
    """
}
