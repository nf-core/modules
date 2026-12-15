// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DASTOOL_FASTATOCONTIG2BIN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: List<Path>,
        extension: String?,
        dastool_fastatocontig2bin_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastatocontig2bin: file("*.tsv"),
    )

    script:
    def args = dastool_fastatocontig2bin_args ?: ''
    def prefix = output_prefix ?: id
    def file_extension = extension ? extension : "fasta"
    def clean_fasta = fasta.join(' ').replaceFirst(/\.gz/, '')
    def decompress_fasta = fasta.join(' ') == clean_fasta ? "" : "gunzip -q -f ${fasta.join(' ')}"
    """
    ${decompress_fasta}

    Fasta_to_Contig2Bin.sh \\
        ${args} \\
        -i . \\
        -e ${file_extension} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
