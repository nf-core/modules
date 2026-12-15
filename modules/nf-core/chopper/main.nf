// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHOPPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        fasta: Path?,
        chopper_args: String?,
        pigz_args: String?,
        pigz_args2: String?,
        output_prefix: String?
    )

    stage:
    stageAs fastq, 'input/*'

    output:
    record(
        id: id,
        fastq: file("*.fastq.gz"),
    )

    script:
    def args = pigz_args ?: ''
    def args2 = chopper_args ?: ''
    def args3 = pigz_args2 ?: ''
    def prefix = output_prefix ?: "${id}.chopper"
    def fasta_filtering = fasta ? "--contam ${fasta}" : ""

    if ("${fastq}" == "${prefix}.fastq.gz") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    """
    pigz \\
        --decompress \\
        --processes ${task.cpus} \\
        --stdout \\
        ${args} \\
        ${fastq} | \\
    chopper \\
        --threads ${task.cpus} \\
        ${fasta_filtering} \\
        ${args2} | \\
    pigz \\
        --processes ${task.cpus} \\
        --stdout \\
        ${args3} > ${prefix}.fastq.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}.chopper"
    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
