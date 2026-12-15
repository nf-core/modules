// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENUNIQ_DOWNLOAD {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pattern: String,
        krakenuniq_download_args: String?
    )

    output:
    record(
        id: id,
        output: file("${pattern}/", type: 'dir'),
    )

    script:
    def args = krakenuniq_download_args ?: ''
    """
    krakenuniq-download \\
        --threads ${task.cpus} \\
        -o ${pattern}/ \\
        ${pattern} \\
        ${args}
    """

    stub:
    """
    mkdir ${pattern}
    """
}
