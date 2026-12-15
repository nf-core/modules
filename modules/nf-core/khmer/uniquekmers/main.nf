// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KHMER_UNIQUEKMERS {
    tag "${fasta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        kmer_size: String,
        khmer_uniquekmers_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.report.txt"),
        kmers: file("*.kmers.txt"),
    )

    script:
    def args = khmer_uniquekmers_args ?: ''
    def prefix = output_prefix ?: id
    """
    unique-kmers.py \\
        -k ${kmer_size} \\
        -R ${prefix}.report.txt \\
        ${args} \\
        ${fasta}

    grep ^number ${prefix}.report.txt | sed 's/^.*:.[[:blank:]]//g' > ${prefix}.kmers.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.report.txt
    touch ${prefix}.kmers.txt
    """
}
