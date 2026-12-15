// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_SAMPLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        seqkit_sample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("${prefix}.${extension}"),
    )

    script:
    def args = seqkit_sample_args ?: ''
    prefix = output_prefix ?: id
    extension = "fastq"
    if ("${fastx}" ==~ /.+\.(fasta|fa|fas|fna|fsa)(\.gz)?/) {
        extension = "fasta"
    }
    extension = fastx.name.endsWith('.gz') ? "${extension}.gz" : extension
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    seqkit \\
        sample \\
        --threads ${task.cpus} \\
        ${args} \\
        ${fastx} \\
        -o ${prefix}.${extension}
    """

    stub:
    def args = seqkit_sample_args ?: ''
    prefix = output_prefix ?: id
    extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta\.gz|.+\.fa|.+\.fa\.gz|.+\.fas|.+\.fas\.gz|.+\.fna|.+\.fna\.gz|.+\.fsa|.+\.fsa\.gz/) {
        extension = "fasta"
    }
    extension = fastx.name.endsWith('.gz') ? "${extension}.gz" : extension
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def create_cmd = extension.endsWith('gz') ? "echo '' | gzip >" : "touch"
    """
    echo ${args}

    ${create_cmd} ${prefix}.${extension}
    """
}
