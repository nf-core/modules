// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BUSCO_DOWNLOAD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        lineage: String,
        busco_download_args: String?
    )

    output:
    record(
        id: id,
        download_dir: file("busco_downloads"),
    )

    script:
    """
    busco \\
        --download ${lineage} \\
        ${busco_download_args ?: ''}
    """

    stub:
    """
    mkdir busco_downloads
    """
}
