// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SMOOTHXG {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        smoothxg_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("*smoothxg.gfa"),
        maf: file("*.maf", optional: true),
    )

    script:
    def args = smoothxg_args ?: ''
    def prefix = output_prefix ?: id
    """
    smoothxg \\
        --threads=${task.cpus} \\
        --gfa-in=${gfa} \\
        --smoothed-out=${prefix}.smoothxg.gfa \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.smoothxg.gfa
    """
}
