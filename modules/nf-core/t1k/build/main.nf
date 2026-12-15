// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process T1K_BUILD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ena: Path?,
        fasta: Path?,
        annotation: Path?,
        t1k_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rna_sequences: file("*_rna_seq.fa", optional: true),
        dna_sequences: file("*_dna_seq.fa", optional: true),
        rna_coordinates: file("*_rna_coord.fa", optional: true),
        dna_coordinates: file("*_dna_coord.fa", optional: true),
        database: file("*.dat", optional: true),
    )

    script:
    def args = t1k_build_args ?: ''
    def prefix = output_prefix ?: id

    def ena_args = ena ? "-d ${ena}" : ''
    def fasta_args = fasta ? "-f ${fasta}" : ''
    def annotation_args = annotation ? "-g ${annotation}" : ''
    """
    t1k-build.pl \\
        ${args} \\
        --prefix ${prefix} \\
        ${ena_args} \\
        ${fasta_args} \\
        ${annotation_args}
    """

    stub:
    def args = t1k_build_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_rna_seq.fa
    touch ${prefix}_dna_seq.fa
    touch ${prefix}_rna_coord.fa
    touch ${prefix}_dna_coord.fa
    touch ${prefix}.dat
    """
}
