// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ORFM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        min_len: String?,
        codon_table_id: String?,
        orfm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fasta"),
    )

    script:
    def args = orfm_args ?: ''
    prefix = output_prefix ?: id

    def codon_table = codon_table_id ?: '1'
    // check if the provided codon table is a valid integer
    if (codon_table.toInteger() <= 0 || codon_table.toInteger() > 26) {
        error("The provided codon table (${codon_table}) should be a valid integer between 1 and 26.")
    }

    def min_orflen = min_len ?: '96'
    // check if the provided minimum ORF length is a multiple of 3
    if (min_orflen.toInteger() % 3 != 0) {
        error("The provided minimum ORF length (${min_orflen}) should be in a multiple of 3.")
    }

    """
    orfm \\
        ${sequence} \\
        -m ${min_orflen} \\
        -c ${codon_table} \\
        -t ${prefix}.fasta \\
        -s \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.fasta
    """
}
