// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESTO_PAIRSEQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        R1_read: Path,
        R2_read: Path,
        barcode_position: String,
        presto_pairseq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: tuple(file("*1_pair-pass.fastq.gz"), file("*2_pair-pass.fastq.gz")),
        logs: file("*_command_log.txt"),
    )

    script:
    def copyfield = [R1: '--1f BARCODE', R2: '--2f BARCODE', R1R2: '--1f BARCODE --2f BARCODE', clustersets: '--1f CLUSTER --2f CLUSTER'][barcode_position] ?: ''
    def args = presto_pairseq_args ?: ''
    def prefix = output_prefix ?: id
    """
    PairSeq.py -1 ${R1_read} \\
               -2 ${R2_read} \\
               --outname ${prefix} \\
               ${copyfield} \\
               ${args} \\
               | tee  ${prefix}_command_log.txt

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-1_pair-pass.fastq.gz \\
          ${prefix}-2_pair-pass.fastq.gz \\
          ${prefix}_command_log.txt
    """
}
