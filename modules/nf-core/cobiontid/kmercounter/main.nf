// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COBIONTID_KMERCOUNTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        kmer_size: String,
        cobiontid_kmercounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        npy: file("*.npy"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = cobiontid_kmercounter_args ?: ""
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"

    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    kmer-counter \\
        -f ${fasta_name} \\
        -k ${kmer_size} \\
        ${args} \\
        -o ${prefix}_kmer_counts.npy

    if [ "${is_compressed}" == "true" ]; then
        rm ${fasta_name}
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_kmer_counts.npy
    """
}
