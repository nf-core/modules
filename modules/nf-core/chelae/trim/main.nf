// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHELAE_TRIM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        adapter_fasta: Path?,
        chelae_trim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.chelae.fastq.gz'),
        json: file('*.chelae.json'),
        metrics: file('*.chelae.tsv'),
    )

    script:
    def args = chelae_trim_args ?: ''
    def prefix = output_prefix ?: id
    def adapter_fasta_arg = adapter_fasta ? "--adapter-fasta ${adapter_fasta}" : ''
    def output_files = single_end ? "${prefix}.chelae.fastq.gz" : "${prefix}_R1.chelae.fastq.gz ${prefix}_R2.chelae.fastq.gz"
    """
    chelae trim \\
        --inputs ${reads.join(' ')} \\
        --outputs ${output_files} \\
        --threads ${task.cpus} \\
        --json ${prefix}.chelae.json \\
        --metrics ${prefix}.chelae.tsv \\
        ${adapter_fasta_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def create_reads = single_end
        ? "echo '' | gzip > ${prefix}.chelae.fastq.gz"
        : "echo '' | gzip > ${prefix}_R1.chelae.fastq.gz ; echo '' | gzip > ${prefix}_R2.chelae.fastq.gz"
    """
    ${create_reads}
    echo '{}' > ${prefix}.chelae.json
    printf 'metric\tvalue\n' > ${prefix}.chelae.tsv
    """
}
