// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAFASTALIGN_INDEX {
    tag "${fasta}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bwafastalign_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("bwafastalign", type: 'dir'),
    )

    script:
    def args = bwafastalign_index_args ?: ''
    def prefix = output_prefix ?: "${fasta}"
    """
    mkdir bwafastalign

    bwa-fastalign index \\
        ${args} \\
        -p bwafastalign/${prefix} \\
        ${fasta}
    """

    stub:
    def prefix = output_prefix ?: "${fasta}"
    """
    mkdir bwafastalign
    touch bwafastalign/${prefix}.amb
    touch bwafastalign/${prefix}.ann
    touch bwafastalign/${prefix}.bwt
    touch bwafastalign/${prefix}.bytesa
    touch bwafastalign/${prefix}.fmt
    touch bwafastalign/${prefix}.kmer
    touch bwafastalign/${prefix}.pac
    touch bwafastalign/${prefix}.sa
    """
}
