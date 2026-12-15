// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLEANIFIER_DOWNLOAD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        version: String,
        cleanifier_download_args: String?
    )

    output:
    record(
        id: id,
        index: file("*.{filter,hash}"),
        info: file("*.info"),
    )

    script:
    """
    cleanifier download \\
        --version ${version} \\
        --dir . \\
        ${cleanifier_download_args ?: ''}

    rm *.tar
    """

    stub:
    def suffix = (version == "exact") ? "hash" : "filter"
    """
    touch index.${suffix}
    touch index.info
    """
}
