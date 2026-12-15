// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_SORT {
    tag id
    label 'process_low'
    // File IO can be a bottleneck. See: https://bioinf.shenwei.me/seqkit/usage/#parallelization-of-cpu-intensive-jobs

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        seqkit_sort_args: String?,
        gzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("${prefix}.*"),
    )

    script:
    def args = seqkit_sort_args ?: ''
    def args2 = gzip_args ?: ''
    prefix = output_prefix ?: id
    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.fsa|.+\.fsa.gz/) {
        extension = "fasta"
    }
    extension = fastx.name.endsWith('.gz') ? "${extension}.gz" : extension
    def call_gzip = extension.endsWith('.gz') ? "| gzip -c ${args2} " : ''
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    seqkit \\
        sort \\
        --threads ${task.cpus} \\
        ${args} \\
        ${fastx} \\
        ${call_gzip} \\
        > ${prefix}.${extension}
    """

    stub:
    def args = seqkit_sort_args ?: ''
    def args2 = gzip_args ?: ''
    prefix = output_prefix ?: id
    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.fsa|.+\.fsa.gz/) {
        extension = "fasta"
    }
    extension = fastx.name.endsWith('.gz') ? "${extension}.gz" : extension
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def create_cmd = extension.endsWith('gz') ? "echo '' | gzip >" : "touch"
    """
    echo ${args}
    echo ${args2}

    ${create_cmd} ${prefix}.${extension}
    """
}
