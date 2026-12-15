// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FCSGX_FETCHDB {
    tag "${manifest.tokenize('/').last().replaceFirst(/\.[^.]*$/, '')}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // URL of manifest. Should not stage locally.
    record(
        id: String,
        manifest: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        database: file(prefix),
    )

    script:
    def manifest_base = manifest.tokenize('/').last().replaceFirst(/\.[^.]*$/, '')
    prefix = output_prefix ?: "gxdb_${manifest_base}"
    """
    sync_files.py \\
        get \\
        --mft "${manifest}" \\
        --dir "${prefix}"
    """

    stub:
    def manifest_base = manifest.tokenize('/').last().replaceFirst(/\.[^.]*$/, '')
    prefix = output_prefix ?: "gxdb_${manifest_base}"
    """
    touch ${prefix}
    """
}
