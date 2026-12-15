// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEVIOSAM2_INDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fai: Path,
        chain: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clft: file("*.clft"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    leviosam2 \\
        index \\
        -c ${chain} \\
        -p ${prefix} \\
        -F ${fai}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.clft
    """
}
