// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COWPY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        text: Path,
        cowpy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    def args = cowpy_args ?: ''
    prefix = output_prefix ?: id
    """
    cat ${text} | cowpy ${args} > ${prefix}.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
