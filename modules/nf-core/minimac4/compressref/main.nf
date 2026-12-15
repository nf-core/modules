// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MINIMAC4_COMPRESSREF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    // Reference index is autodetected from reference file name
    record(
        id: String,
        ref: Path,
        ref_index: Path,
        minimac4_compressref_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        msav: file("*.msav"),
    )

    script:
    def args = minimac4_compressref_args ?: ''
    def prefix = output_prefix ?: id
    """
    minimac4 \\
        --compress-reference ${ref}\\
        ${args} \\
        --threads ${task.cpus} \\
        -o ${prefix}.msav
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.msav
    """
}
