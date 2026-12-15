// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYNCON_DECON {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        asm_1khash: Path,
        asm_1syncseq: Path,
        reads_1khash: Path,
        write_profile: Boolean,
        syncon_decon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        decon: file("*.decon.txt"),
        profile: file("*.profile.txt", optional: true),
    )

    script:
    def args = syncon_decon_args ?: ''
    def prefix = output_prefix ?: id
    def profile_arg = write_profile ? "-p ${prefix}.profile.txt" : ''
    """
    syncon decon \\
        ${args} \\
        -o ${prefix}.decon.txt \\
        ${profile_arg} \\
        ${asm_1khash} \\
        ${asm_1syncseq} \\
        ${reads_1khash}
    """

    stub:
    def args = syncon_decon_args ?: ''
    def prefix = output_prefix ?: id
    def profile_output = write_profile ? "touch ${prefix}.profile.txt" : ''
    """
    echo ${args}

    touch ${prefix}.decon.txt
    ${profile_output}
    """
}
