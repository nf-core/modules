// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQFU_DEREP {
    tag id
    label 'process_low'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        seqfu_derep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*_derep.fasta.gz"),
    )

    script:
    def args = seqfu_derep_args ?: ''
    def prefix = output_prefix ?: "${id}_derep"
    def fasta_files = fastas.collect { fasta_file -> fasta_file.getName() }
    if (fasta_files.any { fasta_file -> fasta_file == "${prefix}.fasta.gz" }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    seqfu \\
        derep \\
        ${args} \\
        ${fastas.join(' ')} | gzip -c > "${prefix}.fasta.gz"
    """

    stub:
    def prefix = output_prefix ?: "${id}_derep"
    """
    echo "" | gzip -c > "${prefix}.fasta.gz"
    """
}
