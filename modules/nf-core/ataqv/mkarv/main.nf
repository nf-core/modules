// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATAQV_MKARV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jsons: Set<Path>,
        ataqv_mkarv_args: String?
    )

    stage:
    stageAs jsons, 'jsons/*'

    output:
    record(
        id: id,
        html: file("html"),
    )

    script:
    """
    mkarv \\
        ${ataqv_mkarv_args ?: ''} \\
        --concurrency ${task.cpus} \\
        --force \\
        ./html/ \\
        jsons/*
    """

    stub:
    """
    mkdir -p html
    touch html/index.html
    """
}
