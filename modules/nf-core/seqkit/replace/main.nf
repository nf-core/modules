// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_REPLACE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        out_ext: String?,
        seqkit_replace_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("*.fast*"),
    )

    script:
    def args = seqkit_replace_args ?: ''
    def prefix = output_prefix ?: id
    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.faa|.+\.faa.gz/) {
        extension = "fasta"
    }
    def isgz = ""
    if ("${fastx}" ==~ /.+\.gz/) {
        isgz = ".gz"
    }
    def endswith = out_ext ?: "${extension}${isgz}"
    """
    seqkit \\
        replace \\
        ${args} \\
        --threads ${task.cpus} \\
        -i ${fastx} \\
        -o ${prefix}.${endswith}
    """

    stub:
    def args = seqkit_replace_args ?: ''
    def prefix = output_prefix ?: id
    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.faa|.+\.faa.gz/) {
        extension = "fasta"
    }
    def isgz = ""
    if ("${fastx}" ==~ /.+\.gz/) {
        isgz = ".gz"
    }
    def endswith = out_ext ?: "${extension}${isgz}"

    def create_cmd = endswith.endsWith('gz') ? "echo '' | gzip >" : "touch"
    """
    echo ${args}

    ${create_cmd} ${prefix}.${endswith}
    """
}
