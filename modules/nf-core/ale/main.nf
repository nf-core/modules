// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ALE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        asm: Path,
        bam: Path,
        ale_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ale: file("*_ALEoutput.txt"),
    )

    script:
    def args = ale_args ?: ''
    def prefix = output_prefix ?: id
    """
    ALE \\
        ${args} \\
        ${bam} \\
        ${asm} \\
        ${prefix}_ALEoutput.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_ALEoutput.txt
    """
}
