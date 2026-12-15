// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INSITUGAME {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        spatial_data: Path,
        insitugame_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file("${prefix}_results.json"),
        tables: file("${prefix}_tables.csv"),
    )

    script:
    prefix = output_prefix ?: id
    """
    insitugame \\
        ${insitugame_args ?: ''} \\
        --input "${spatial_data}" \\
        --output-prefix "${prefix}"
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}_results.json"
    touch "${prefix}_tables.csv"
    """
}
