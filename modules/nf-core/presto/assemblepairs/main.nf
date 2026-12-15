// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESTO_ASSEMBLEPAIRS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads_1: Path,
        reads_2: Path,
        reference: Path?,
        mode: String,
        presto_assemblepairs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("${prefix}_assemble-pass.{fastq,fastq.gz,fq,fq.gz}", optional: true),
        reads_fail: files("${prefix}-{1,2}_assemble-fail.{fastq,fastq.gz,fq,fq.gz}", optional: true),
        log: file("${prefix}_assemble.log"),
        command_log: file("${prefix}_command_log.txt"),
    )

    script:
    def args = presto_assemblepairs_args ?: ''
    prefix = output_prefix ?: id
    def ref = reference ? "-r \"${reference}\"" : ''
    """
    AssemblePairs.py ${mode} \\
        -1 "${reads_1}" \\
        -2 "${reads_2}" \\
        ${ref} \\
        --outname "${prefix}" \\
        --log "${prefix}_assemble.log" \\
        --failed \\
        --nproc ${task.cpus} \\
        ${args} \\
        > ${prefix}_command_log.txt
    """

    stub:
    def args = presto_assemblepairs_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"
    echo "" | gzip > ${prefix}_assemble-pass.fastq.gz
    echo "" | gzip > ${prefix}-1_assemble-fail.fastq.gz
    echo "" | gzip > ${prefix}-2_assemble-fail.fastq.gz
    touch ${prefix}_assemble.log \\
          ${prefix}_command_log.txt
    """
}
