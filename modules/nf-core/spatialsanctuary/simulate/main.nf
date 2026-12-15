// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPATIALSANCTUARY_SIMULATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        spatialsanctuary_simulate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*_sanctuary.json"),
    )

    script:
    def args = spatialsanctuary_simulate_args ?: ''
    def prefix = output_prefix ?: id
    """
    spatial-sanctuary simulate \\
        --json \\
        --out "${prefix}_sanctuary.json" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}_sanctuary.json"
    """
}
