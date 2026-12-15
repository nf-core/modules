// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_ESLSFETCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqfile: Path,
        ssi: Path,
        keyfile: Path,
        hmmer_eslsfetch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sequences: file("${prefix}.fasta"),
    )

    script:
    def args = hmmer_eslsfetch_args ?: ''
    prefix = output_prefix ?: id
    """
    esl-sfetch -f ${args} -o ${prefix}.fasta ${seqfile} ${keyfile}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    """
}
