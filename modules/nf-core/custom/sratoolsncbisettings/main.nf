// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_SRATOOLSNCBISETTINGS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ids: String
    )

    stage:
    stageAs file("${moduleDir}/scripts/detect_ncbi_settings.sh", checkIfExists: true), 'detect_ncbi_settings.sh'

    output:
    record(
        id: id,
        ncbi_settings: file('*.mkfg'),
    )

    script:
    """
    ./detect_ncbi_settings.sh
    """

    stub:
    """
    touch user-settings.mkfg
    """
}
