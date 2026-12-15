// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VG_INDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        vg_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xg: file("*.xg"),
        vg_index: file("*.vgi", optional: true),
    )

    script:
    def prefix = output_prefix ?: id

    """
    vg index \\
        --temp-dir . \\
        --threads ${task.cpus} \\
        --xg-name ${prefix}.xg \\
        ${input.join(' ')}
    """

    stub:
    def args = vg_index_args ?: ''
    def prefix = output_prefix ?: id

    def vg_index = args.contains('--index-sorted-vg') ? "touch ${prefix}.vg.vgi" : ""

    """
    touch ${prefix}.xg
    ${vg_index}
    """
}
