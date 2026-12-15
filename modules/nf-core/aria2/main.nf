// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARIA2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        source_url: String,
        aria2_args: String?
    )

    output:
    record(
        id: id,
        downloaded_file: file(downloaded_file),
    )

    script:
    def args = aria2_args ?: ''
    downloaded_file = source_url.tokenize("/")[-1]

    """
    aria2c \\
        --check-certificate=false \\
        ${args} \\
        ${source_url}
    """

    stub:
    def args = aria2_args ?: ''
    downloaded_file = source_url.tokenize("/")[-1]

    """
    echo ${args}

    touch ${downloaded_file}
    """
}
