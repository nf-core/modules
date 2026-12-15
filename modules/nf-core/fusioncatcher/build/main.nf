// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUSIONCATCHER_BUILD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fusioncatcher_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reference: file(prefix),
    )

    script:
    prefix = output_prefix ?: id
    """
    fusioncatcher-build \\
        ${fusioncatcher_build_args ?: ''} \\
        --output=${prefix} \\
        --threads=${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    """
}
