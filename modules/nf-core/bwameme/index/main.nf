// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEME_INDEX {
    tag "${fasta}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bwameme_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("bwameme", type: 'dir'),
    )

    script:
    def args = bwameme_index_args ?: ''
    def prefix = output_prefix ?: "${fasta}"
    """
    mkdir bwameme

    bwa-meme index \\
        ${args} \\
        -t ${task.cpus} \\
        -p bwameme/${prefix} \\
        ${fasta}

    build_rmis_dna.sh bwameme/${prefix}
    """

    stub:
    def prefix = output_prefix ?: "${fasta}"
    """
    mkdir bwameme
    touch bwameme/${prefix}.0123
    touch bwameme/${prefix}.ann
    touch bwameme/${prefix}.pac
    touch bwameme/${prefix}.amb
    touch bwameme/${prefix}.pos_packed
    touch bwameme/${prefix}.suffixarray_uint64
    touch bwameme/${prefix}.suffixarray_uint64_L0_PARAMETERS
    touch bwameme/${prefix}.suffixarray_uint64_L1_PARAMETERS
    touch bwameme/${prefix}.suffixarray_uint64_L2_PARAMETERS
    """
}
