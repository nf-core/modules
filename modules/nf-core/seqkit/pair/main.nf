// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_PAIR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seqkit_pair_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.paired.fastq.gz"),
        unpaired_reads: files("*.unpaired.fastq.gz", optional: true),
    )

    script:
    def args = seqkit_pair_args ?: ''
    """
    seqkit \\
        pair \\
        -1 ${reads[0]} \\
        -2 ${reads[1]} \\
        ${args} \\
        --threads ${task.cpus}

    # gzip fastq
    find . -maxdepth 1 -name "*.fastq" -exec gzip {} \\;
    """

    stub:
    def args = seqkit_pair_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}_1.paired.fastq.gz
    echo "" | gzip > ${prefix}_2.paired.fastq.gz
    """
}
