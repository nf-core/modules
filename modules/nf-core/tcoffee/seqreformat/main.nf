// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_SEQREFORMAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        tcoffee_seqreformat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        formatted_file: file("${prefix}.txt"),
    )

    script:
    def args = tcoffee_seqreformat_args ?: ''
    prefix = output_prefix ?: id
    """
    export TEMP='./'
    t_coffee -other_pg seq_reformat \
        -in ${infile} \
        ${args} \
        > "${prefix}.txt"
    """

    stub:
    prefix = output_prefix ?: id
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    touch "${prefix}.txt"
    """
}
