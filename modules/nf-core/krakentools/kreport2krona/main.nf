// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENTOOLS_KREPORT2KRONA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kreport: Path,
        krakentools_kreport2krona_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    def args = krakentools_kreport2krona_args ?: ''
    prefix = output_prefix ?: id
    if (kreport.name == "${prefix}.txt") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    kreport2krona.py \\
        -r "${kreport}" \\
        -o "${prefix}.txt" \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.txt"
    """
}
