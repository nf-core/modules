// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_FASTQFILTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        vsearch_fastqfilter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
        log: file("*.log"),
    )

    script:
    def args = vsearch_fastqfilter_args ?: ''
    def prefix = output_prefix ?: id
    """
    vsearch \\
        --fastq_filter ${fastq} \\
        ${args} \\
        --fastaout ${prefix}.fasta 2>&1 | tee ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    touch ${prefix}.log
    """
}
