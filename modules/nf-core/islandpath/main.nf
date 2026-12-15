// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISLANDPATH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome: Path,
        islandpath_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
        log: file("Dimob.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    islandpath \\
        ${genome} \\
        ${prefix}.gff \\
        ${islandpath_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gff
    touch Dimob.log
    """
}
