// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRABZ_DECOMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive: Path,
        crabz_decompress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        file: file("*.*"),
    )

    script:
    def args = crabz_decompress_args ?: ''
    def prefix = output_prefix ?: archive.name.replaceFirst(/\.gz/, '')
    """
    crabz \\
        ${args} \\
        -d \\
        -p ${task.cpus} \\
        -o ${prefix} \\
        ${archive}
    """

    stub:
    def prefix = output_prefix ?: archive.name.replaceFirst(/\.gz/, '')
    """
    touch ${prefix}
    """
}
