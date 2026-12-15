// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_RMDUP {
    tag id
    label 'process_low'
    // File IO can be a bottleneck. See: https://bioinf.shenwei.me/seqkit/usage/#parallelization-of-cpu-intensive-jobs

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        seqkit_rmdup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("${prefix}.${extension}"),
        log: file("*.log"),
    )

    script:
    def args = seqkit_rmdup_args ?: ''
    prefix = output_prefix ?: id
    extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.fsa|.+\.fsa.gz/) {
        extension = "fasta"
    }
    extension = "${fastx}".endsWith('.gz') ? "${extension}.gz" : extension
    // SeqKit/rmdup takes care of compressing the output: https://bioinf.shenwei.me/seqkit/usage/#rmdup
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    seqkit \\
        rmdup \\
        --threads ${task.cpus} \\
        ${args} \\
        ${fastx} \\
        -o ${prefix}.${extension} \\
        2>| >(tee ${prefix}.log >&2)
    """

    stub:
    def args = seqkit_rmdup_args ?: ''
    prefix = output_prefix ?: id
    extension = "fastq"
    if ("${fastx}" ==~ /.+\.fasta|.+\.fasta.gz|.+\.fa|.+\.fa.gz|.+\.fas|.+\.fas.gz|.+\.fna|.+\.fna.gz|.+\.fsa|.+\.fsa.gz/) {
        extension = "fasta"
    }
    extension = "${fastx}".endsWith('.gz') ? "${extension}.gz" : extension
    if ("${prefix}.${extension}" == "${fastx}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def create_cmd = extension.endsWith('gz') ? "echo '' | gzip >" : "touch"
    """
    echo ${args}

    ${create_cmd} ${prefix}.${extension}
    echo \\
        '[INFO] 0 duplicated records removed' \\
        > ${prefix}.log
    """
}
