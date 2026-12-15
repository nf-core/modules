// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOHANSEL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqs: List<Path>,
        scheme_metadata: Path?,
        biohansel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file("${prefix}-summary.txt"),
        kmer_results: file("${prefix}-kmer-results.txt"),
        simple_summary: file("${prefix}-simple-summary.txt"),
    )

    script:
    def args = biohansel_args ?: ''
    prefix = output_prefix ?: id
    def scheme_metadata_opt = scheme_metadata ? "--scheme-metadata ${scheme_metadata}" : ""
    def input_type = seqs[1] == null ? "" : "--paired-reads"
    """
    hansel \\
        ${args} \\
        ${scheme_metadata_opt} \\
        --threads ${task.cpus} \\
        --output-summary ${prefix}-summary.txt \\
        --output-kmer-results ${prefix}-kmer-results.txt \\
        --output-simple-summary ${prefix}-simple-summary.txt \\
        ${input_type} \\
        ${seqs.join(' ')}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}-summary.txt
    touch ${prefix}-kmer-results.txt
    touch ${prefix}-simple-summary.txt
    """
}
