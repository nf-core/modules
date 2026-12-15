// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_SAMPLES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: List<Path>?,
        fai: List<Path>?,
        samtools_samples_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = samtools_samples_args ?: ''
    def prefix = output_prefix ?: id
    // Wrapping fasta in a list in case there is exactly one (in that case it's a bare path)
    def fasta_arg = fasta ? fasta.collect { fasta_file -> "-f ${fasta_file}" }.join(' ') : ''
    def out_arg = "-o ${prefix}.tsv"
    def bai_arg = args.contains('-X') ? "${bai}" : ''
    """
    samtools samples \\
        ${args} \\
        ${fasta_arg} \\
        ${out_arg} \\
        ${bam} \\
        ${bai_arg}
    """

    stub:
    def args = samtools_samples_args ?: ''
    def prefix = output_prefix ?: id
    // Write header if requested because the output will likely be parsed by Nextflow
    def headers = ''
    if (args.contains('-h\\n')) {
        headers = "#SM\tPATH"
        if (args.contains('-i')) {
            headers += "\tINDEX"
        }
        if (fasta) {
            headers += "\tREFERENCE"
        }
    }
    """
    echo ${args}
    echo -ne "${headers}" > ${prefix}.tsv
    """
}
