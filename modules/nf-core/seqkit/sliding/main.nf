// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_SLIDING {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        seqkit_sliding_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("*.fast*"),
    )

    script:
    def args = seqkit_sliding_args ?: ''
    def prefix = output_prefix ?: id
    def extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta$|.+\.fa$|.+\.fas$|.+\.fna$/) {
        extension = "fasta"
    }
    """
    seqkit \\
        sliding \\
        ${fastx} \\
        ${args} \\
        --threads ${task.cpus} \\
        -o ${prefix}.${extension}
    """

    stub:
    def args = seqkit_sliding_args ?: ''
    prefix = output_prefix ?: id
    extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta$|.+\.fa$|.+\.fas$|.+\.fna$/) {
        extension = "fasta"
    }
    """
    echo ${args}

    touch ${prefix}.${extension}
    """
}
