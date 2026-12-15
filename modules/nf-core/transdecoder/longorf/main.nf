// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRANSDECODER_LONGORF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        transdecoder_longorf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pep: file("${output_dir_name}/*.pep"),
        gff3: file("${output_dir_name}/*.gff3"),
        cds: file("${output_dir_name}/*.cds"),
        dat: file("${output_dir_name}/*.dat"),
        folder: file(output_dir_name, type: 'dir'),
    )

    script:
    def args = transdecoder_longorf_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_no_gz = "${fasta}".replaceFirst(/\.gz/, '')
    output_dir_name = "${id}/${fasta_no_gz}.transdecoder_dir"
    """
    TransDecoder.LongOrfs \\
        ${args} \\
        -O ${prefix} \\
        -t \\
        ${fasta}
    """

    stub:
    def fasta_no_gz = "${fasta}".replaceFirst(/\.gz/, '')
    output_dir_name = "${id}/${fasta_no_gz}.transdecoder_dir"
    """
    mkdir -p ${output_dir_name}

    touch ${output_dir_name}/longest_orfs.pep
    touch ${output_dir_name}/longest_orfs.gff3
    touch ${output_dir_name}/longest_orfs.cds
    touch ${output_dir_name}/base_freqs.dat
    """
}
