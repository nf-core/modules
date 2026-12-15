// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WHATSHAP_HAPLOTAG {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        bam: Path,
        bai: Path,
        fasta: Path?,
        fai: Path?,
        include_tsv_output: Boolean,
        whatshap_haplotag_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        tsv: file("*.{tsv,tsv.gz}", optional: true),
    )

    script:
    def args = whatshap_haplotag_args ?: ''
    def prefix = output_prefix ?: "${id}_haplotagged"

    def reference = fasta ? "--reference ${fasta}" : "--no-reference"
    def output_tsv = include_tsv_output ? "--output-haplotag-list ${prefix}.tsv.gz" : ''

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    whatshap haplotag \\
        ${args} \\
        -o ${prefix}.bam \\
        ${reference} \\
        --output-threads ${task.cpus} \\
        ${output_tsv} \\
        ${vcf} \\
        ${bam}
    """

    stub:
    def args = whatshap_haplotag_args ?: ''
    def prefix = output_prefix ?: id

    def output_tsv = include_tsv_output ? "echo '' | gzip > ${prefix}.tsv.gz" : ''
    """
    touch ${prefix}.bam
    ${output_tsv}

    echo ${args}
    """
}
