// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFFREAD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        fasta: Path?,
        gffread_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("*.gtf", optional: true),
        gffread_gff: file("*.gff3", optional: true),
        gffread_fasta: file("*.fasta", optional: true),
        bed: file("*.bed", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = gffread_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--bed") ? 'bed' : (args.contains("--table") ? 'tsv' : (args.contains("-T") ? 'gtf' : ((['-w', '-x', '-y'].any { flag -> args.contains(flag) }) ? 'fasta' : 'gff3')))
    def gff_gz = gff.name.endsWith('.gz')
    def fasta_gz = fasta && fasta.name.endsWith('.gz')
    def fasta_in = fasta_gz ? fasta.baseName : "${fasta}"
    def fasta_arg = fasta ? "-g ${fasta_in}" : ''
    def output_name = "${prefix}.${extension}"
    def output = extension == "fasta" ? output_name : "-o ${output_name}"
    def args_sorted = args.replaceAll(/(.*)(-[wxy])(.*)/, '$1 $3 $2').trim()
    // args_sorted  = Move '-w', '-x', and '-y' to the end of the args string as gffread expects the file name after these parameters
    if (output_name in ["${gff}", "${fasta}", fasta_in]) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    // gffread cannot read gzipped input: a gzipped gff yields no features, without an error
    """
    ${fasta_gz ? "gunzip -c ${fasta} > ${fasta_in}" : ''}

    ${gff_gz ? "gunzip -c ${gff} |" : ''} gffread \\
        ${gff_gz ? '-' : "${gff}"} \\
        ${fasta_arg} \\
        ${args_sorted} \\
        ${output}

    ${fasta_gz ? "rm -f ${fasta_in} ${fasta_in}.fai" : ''}
    """

    stub:
    def args = gffread_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--bed") ? 'bed' : (args.contains("--table") ? 'tsv' : (args.contains("-T") ? 'gtf' : ((['-w', '-x', '-y'].any { flag -> args.contains(flag) }) ? 'fasta' : 'gff3')))
    def fasta_in = fasta && fasta.name.endsWith('.gz') ? fasta.baseName : "${fasta}"
    def output_name = "${prefix}.${extension}"
    if (output_name in ["${gff}", "${fasta}", fasta_in]) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    """
    touch ${output_name}
    """
}
