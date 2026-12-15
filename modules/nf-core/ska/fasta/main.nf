// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKA_FASTA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        fasta_list: Path?,
        ska_fasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        skf: file("*.skf"),
    )

    script:
    def args = ska_fasta_args ?: ''
    def prefix = output_prefix ?: id
    def arg_list = fasta_list ? "-f ${fasta_list}" : ''
    """
    ska fasta \\
        ${args} \\
        ${fastas.join(' ')} \\
        ${arg_list} \\
        -o ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.skf
    """
}
