// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_TAB2FX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        text: Path,
        out_ext: String?,
        seqkit_tab2fx_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastx: file("*.f*"),
    )

    script:
    def args = seqkit_tab2fx_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = out_ext ?: "fa.zst"
    """
    seqkit \\
        tab2fx \\
        ${args} \\
        --threads ${task.cpus} \\
        ${text} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def args = seqkit_tab2fx_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = out_ext ?: "fa.zst"
    """
    echo ${args}

    touch ${prefix}.${suffix}
    """
}
