// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ZIP {
    tag prefix
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files: List<Path>,
        zip_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs files, 'inputs/*'

    output:
    record(
        id: id,
        zipped_archive: file("${prefix}.zip"),
    )

    script:
    def args = zip_args ?: ''

    prefix = output_prefix ?: id ?: 'zipped_files'
    """
    7z \\
        a \\
        -l \\
        ${args} \\
        "${prefix}.zip" ./inputs/*
    """

    stub:
    prefix = output_prefix ?: id ?: 'zipped_files'
    """
    touch ${prefix}.zip
    """
}
