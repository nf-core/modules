// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROOVFRAME_FIX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fa: Path,
        tsv: Path,
        proovframe_fix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        out_fa: file("*.fa"),
    )

    script:
    def args = proovframe_fix_args ?: ''
    def prefix = output_prefix ?: id
    """
    proovframe   \\
        fix \\
        ${args} \\
        -o ${prefix}.fa  \\
        ${fa} \\
        ${tsv}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    """
}
