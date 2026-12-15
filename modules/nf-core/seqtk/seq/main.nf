// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_SEQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        seqtk_seq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("*.gz"),
    )

    script:
    def args = seqtk_seq_args ?: ''
    def prefix = output_prefix ?: id

    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz/ || args ==~ /\-[aA]/) {
        extension = "fasta"
    }
    """
    seqtk \\
        seq \\
        ${args} \\
        ${fastx} | \\
        gzip -c > ${prefix}.seqtk-seq.${extension}.gz
    """

    stub:
    def args = ''
    def prefix = output_prefix ?: id

    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz/ || args ==~ /\-[aA]/) {
        extension = "fasta"
    }
    """
    echo "" | gzip > ${prefix}.seqtk-seq.${extension}.gz
    """
}
