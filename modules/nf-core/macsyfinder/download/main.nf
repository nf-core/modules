// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MACSYFINDER_DOWNLOAD {
    tag model_name
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        model_name: String,
        macsyfinder_download_args: String?
    )

    output:
    record(
        id: id,
        models: file("models", type: 'dir'),
    )

    script:
    def args = macsyfinder_download_args ?: ''
    """
    # msf_data installs models into the current directory by default
    # We'll create a models directory to store them
    mkdir -p models

    msf_data install \\
        --target models \\
        ${args} \\
        ${model_name}
    """

    stub:
    """
    mkdir -p models/${model_name}
    touch models/${model_name}/definitions.txt
    """
}
