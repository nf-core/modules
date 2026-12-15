// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_EASYCLUSTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        mmseqs_easycluster_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        representatives: file("*rep_seq.fasta"),
        fasta: file("*all_seqs.fasta"),
        tsv: file("*.tsv"),
    )

    script:
    def args = mmseqs_easycluster_args ?: ''
    def prefix = output_prefix ?: id
    """
    mmseqs \\
        easy-cluster \\
        ${sequence} \\
        ${prefix} \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus}

    """

    stub:
    def args = mmseqs_easycluster_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tsv
    touch ${prefix}_rep_seq.fasta
    touch ${prefix}_all_seqs.fasta

    """
}
