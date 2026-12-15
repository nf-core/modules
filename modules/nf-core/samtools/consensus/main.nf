// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_CONSENSUS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        samtools_consensus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta", optional: true),
        fastq: file("*.fastq", optional: true),
        pileup: file("*.pileup", optional: true),
    )

    script:
    def args = samtools_consensus_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-f fastq")
        ? "fastq"
        : args.contains("-f pileup")
            ? "pileup"
            : args.contains("-f fasta")
                ? "fasta"
                : "fasta"

    """
    samtools \\
        consensus \\
        ${args} \\
        -@ ${task.cpus} \\
        -o ${prefix}.${extension} \\
        ${input}
    """

    stub:
    def args = samtools_consensus_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-f fastq")
        ? "fastq"
        : args.contains("-f pileup")
            ? "pileup"
            : args.contains("-f fasta")
                ? "fasta"
                : "fasta"

    """
    touch ${prefix}.${extension}
    """
}
