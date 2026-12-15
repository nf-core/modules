// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_FX2TAB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        out_ext: String?,
        seqkit_fx2tab_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        text: file("*.txt*"),
    )

    script:
    def args = seqkit_fx2tab_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = out_ext ?: "txt.zst"
    """
    seqkit \\
        fx2tab \\
        ${args} \\
        --threads ${task.cpus} \\
        ${fastx} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def args = seqkit_fx2tab_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = out_ext ?: "txt.zst"
    """
    echo ${args}

    touch ${prefix}.${suffix}
    """
}
