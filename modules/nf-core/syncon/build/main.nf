// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYNCON_BUILD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        syncon_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        onekhash: file("*.1khash"),
        onesyncseq: file("*.1syncseq"),
    )

    script:
    def args = syncon_build_args ?: ''
    def prefix = output_prefix ?: id
    """
    syncon build \\
        ${args} \\
        -T ${task.cpus} \\
        -o ${prefix} \\
        ${sequences}
    """

    stub:
    def args = syncon_build_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.1khash
    touch ${prefix}.1syncseq
    """
}
