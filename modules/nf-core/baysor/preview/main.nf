// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAYSOR_PREVIEW {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        transcripts: Path,
        config: Path,
        baysor_preview_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("${prefix}_preview.html"),
    )

    script:
    def args = baysor_preview_args ?: ''
    prefix = output_prefix ?: id
    """
    export JULIA_NUM_THREADS=${task.cpus}

    baysor \\
        preview \\
        ${transcripts} \\
        --config ${config} \\
        --output ${prefix}_preview.html \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}_preview.html"
    """
}
