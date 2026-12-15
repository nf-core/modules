// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UNZIP {
    tag "${archive}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive: Path,
        unzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        unzipped_archive: file("${prefix}/"),
    )

    script:
    def args = unzip_args ?: ''
    prefix = output_prefix ?: id ?: archive.baseName
    """
    7za \\
        x \\
        -o"${prefix}"/ \\
        ${args} \\
        ${archive}
    """

    stub:
    prefix = output_prefix ?: id ?: archive.baseName
    """
    mkdir "${prefix}"
    """
}
