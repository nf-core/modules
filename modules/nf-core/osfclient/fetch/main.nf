// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OSFCLIENT_FETCH {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        project_id: String,
        path: String,
        osfclient_fetch_args: String?
    )

    output:
    record(
        id: id,
        download_files: file("${outname}"),
    )

    script:
    def args = osfclient_fetch_args ?: ''
    outname = path.tokenize('/').last()
    """
    osf \\
        -p ${project_id} \\
        fetch ${path} \\
        ${args}
    """

    stub:
    outname = path.tokenize('/').last()
    """
    touch ${outname}
    """
}
